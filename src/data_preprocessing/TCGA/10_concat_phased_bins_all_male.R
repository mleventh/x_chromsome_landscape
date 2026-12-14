library(data.table)
library(ComplexHeatmap)
library(circlize)
library(glue)
library(optparse)

determine_anchor_overlap <- function(rep1_anchor, rep2_anchor, max_gap = -1L) {
  rep1_ranges <- GenomicRanges::makeGRangesFromDataFrame(rep1_anchor)
  rep2_ranges <- GenomicRanges::makeGRangesFromDataFrame(rep2_anchor)
  
  # adjust seq levels
  seq_levels_r1 <- GenomeInfoDb::seqlevels(rep1_ranges)
  seq_levels_r2 <- GenomeInfoDb::seqlevels(rep2_ranges)
  combined_seq_levels <- stringr::str_sort(union(seq_levels_r1,
                                                 seq_levels_r2))
  GenomeInfoDb::seqlevels(rep1_ranges) <- combined_seq_levels
  GenomeInfoDb::seqlevels(rep2_ranges) <- combined_seq_levels
  
  # get overlap between replicates, accept 1000 bp gap
  overlap_df <- data.frame(GenomicRanges::findOverlaps(rep1_ranges,
                                                       rep2_ranges,
                                                       maxgap = max_gap))
  colnames(overlap_df) <- c("rep1_idx", "rep2_idx")
  return(overlap_df)
}

option_list <- parse_args(OptionParser(
  usage = "%prog [options] callstat indir outdir",
  description="filter callstat file to hets",option_list=list(
    make_option(c("-v", "--verbose"), action="store_true", default=TRUE,
                help="Print extra output [default]"),
    make_option(c("-q", "--quietly"), action="store_false",
                dest="verbose", help="Print little output"),
    make_option(c("-c", "--cohort"), type="character", 
                help="cohort",
                default='GBM'))))

cohort<-option_list$cohort

for(cohort in c(cohort)){
  print(cohort)
  
  chr.arms<-fread("references/ChrArms.txt")
  x.chrom.lim<-chr.arms$right[chr.arms$label%in%c("chrXq")]
  
  individ<-fread(paste0("TCGA_terra_metadata/",cohort,"_participant.tsv"))
  female.samples<-individ$submitter_id[individ$gender%in%c("male")]
  direc.phase<-paste0("/czlab/mleventh/TCGA_phase/",cohort,
                      "/AD_corrected_read_counts/refilter/")
  file.phase<-dir(direc.phase)
  
  segcompile<-fread(glue(
    "{cohort}/AS_CN_analyze/CN_annotated_segfiles.txt"))
  segcompile$individ_id<-gsub("-[0-9A-Z]+$","",segcompile$sample_id)
  segcompile<-segcompile[segcompile$individ_id%in%female.samples,]
  segcompile$active_x<-"A"
  segcompile$inactive_x<-"B"
  
  segcompile$Chromosome<-gsub("chr","",segcompile$Chromosome)
  segcompile$A_new<-segcompile$A_corr
  segcompile$B_new<-segcompile$B_corr
  
  segcompile$A_new[segcompile$Chromosome%in%c("X")&
                     segcompile$active_x%in%c("B")]<-segcompile$B_corr[segcompile$Chromosome%in%c("X")&
                                                                         segcompile$active_x%in%c("B")]
  segcompile$B_new[segcompile$Chromosome%in%c("X")&
                     segcompile$inactive_x%in%c("A")]<-segcompile$A_corr[segcompile$Chromosome%in%c("X")&
                                                                           segcompile$inactive_x%in%c("A")]
  
  ov.pur.ploid<-fread(glue("TCGA_terra_metadata/{cohort}.tsv"))
  
  if(c("abs2_manual_review_ploidy")%in%colnames(ov.pur.ploid)){
    ov.pur.ploid$abs2_ploidy_WGS<-as.numeric(ov.pur.ploid$abs2_manual_review_ploidy)
    ov.pur.ploid$abs2_purity_WGS<-as.numeric(ov.pur.ploid$abs2_manual_review_purity)
  }
  
  in.mat.a<-data.table()
  
  for(subid in unique(segcompile$sample_id)){
    print(subid)
    
    if(file.exists(paste0(direc.phase,subid,"_AD_corrected_read_counts.txt"))){
      tmpfile<-fread(paste0(direc.phase,subid,"_AD_corrected_read_counts.txt"),
                     select =c("CONTIG","START","END","phased_AF",
                               "A","B","normalized_coverage"))
      tmpfile$chr<-gsub("chr","",tmpfile$CONTIG)
      colnames(tmpfile)[colnames(tmpfile)%in%c("START","END")]<-c("start","end")
      
      ## assign PAR1 and PAR2 as separate chromosomes
      tmpfile$chr[tmpfile$chr%in%c("X")&
                    tmpfile$start<=2781479]<-"PAR1"
      tmpfile$chr[tmpfile$chr%in%c("X")&
                    tmpfile$start>=155701383]<-"PAR2"
      
      ov.pur.sample<-ov.pur.ploid[ov.pur.ploid$tumor_submitter_id%in%c(subid)]
      if(nrow(ov.pur.sample)>0){
        tmp.ploid<-as.numeric(ov.pur.sample$abs2_ploidy_WGS)
        tmp.pur<-as.numeric(ov.pur.sample$abs2_purity_WGS)
        corr.A<-unlist(tmpfile$A*(0.5*tmp.ploid+(1/tmp.pur)-1)-(1/tmp.pur)+1)
        corr.B<-unlist(tmpfile$B*(0.5*tmp.ploid+(1/tmp.pur)-1)-(1/tmp.pur)+1)
        
        tmpfile$A_corr<-corr.A
        tmpfile$B_corr<-corr.B
        
        norm.factor<-unique((
          tmpfile$normalized_coverage[
            !tmpfile$CONTIG%in%c("chrX")]*tmpfile$phased_AF[
              !tmpfile$CONTIG%in%c("chrX")])/tmpfile$A[
                !tmpfile$CONTIG%in%c("chrX")])
        norm.factor<-norm.factor[!is.na(norm.factor)&!duplicated(norm.factor)]
        tmpfile$A_corr[tmpfile$chr%in%c("X")]<-unlist((
          tmpfile$normalized_coverage[tmpfile$chr%in%c("X")]/norm.factor[1])*(
          0.5*tmp.ploid+(1/tmp.pur)-1)-(1/tmp.pur)+1)
        tmpfile$B_corr[tmpfile$chr%in%c("X")]<-NA
      }
    }else{
      next
    }
    
    tmp.dt.a<-tmpfile[,c("chr","start","end","A_corr"),with=FALSE]
    colnames(tmp.dt.a)[4]<-"CN"
    tmp.dt.a$sample_id<-subid
    tmp.dt.a$chr[tmp.dt.a$chr%in%c("X")]<-"Xa"
    tmp.dt.a$haplotype<-"A"
    
    tmp.dt.b<-tmpfile[,c("chr","start","end","B_corr"),with=FALSE]
    colnames(tmp.dt.b)[4]<-"CN"
    tmp.dt.b$sample_id<-subid
    tmp.dt.b$chr[tmp.dt.b$chr%in%c("X")]<-"Xi"
    tmp.dt.b$haplotype<-"B"
    
    in.mat.a<-rbind(in.mat.a,tmp.dt.a,tmp.dt.b)
  }
  
  write.table(in.mat.a,glue(
    "{cohort}/AS_CN_analyze/all_male_allele_frac.txt"),
    sep='\t',quote=F,row.names=F)
}
