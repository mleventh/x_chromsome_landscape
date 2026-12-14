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
                default='CCLE_phase'))))

cohort<-option_list$cohort

for(cohort in c(cohort)){
  print(cohort)
  
  chr.arms<-fread("references/ChrArms.txt")
  x.chrom.lim<-chr.arms$right[chr.arms$label%in%c("chrXq")]
  
  individ<-fread(paste0("TCGA_terra_metadata/",cohort,".tsv"))
  female.samples<-individ$cell_line_name_stripped[individ$sex%in%c("male")]
  direc.phase<-paste0(cohort,"/AD_corrected_read_counts/")
  file.phase<-dir(direc.phase)
  
  segcompile<-fread(glue(
    "{cohort}/AS_CN_analyze/CN_annotated_segfiles.txt"))
  segcompile$individ_id<-gsub("-[0-9A-Z]+$","",segcompile$sample_id)
  segcompile<-segcompile[segcompile$individ_id%in%female.samples,]
  segcompile$active_x<-"A"
  segcompile$inactive_x<-"B"
  
  segcompile$Chromosome<-gsub("chr","",segcompile$Chromosome)
  
  in.mat.a<-data.table()
  
  for(subid in unique(segcompile$sample_id)){
    print(subid)
    
    if(file.exists(paste0(direc.phase,subid,"_AD_corrected_read_counts.txt"))){
      tmpfile<-fread(paste0(direc.phase,subid,"_AD_corrected_read_counts.txt"),
                     select =c("CONTIG","START","END","phased_AF",
                               "A","B","normalized_coverage"))
      A.vals<-tmpfile$A
      B.vals<-tmpfile$B

      tmpfile$B<-A.vals
      tmpfile$A<-B.vals
      
      tmpfile$A[tmpfile$CONTIG%in%c("chrX")]<-A.vals[tmpfile$CONTIG%in%c("chrX")]
      tmpfile$B[tmpfile$CONTIG%in%c("chrX")]<-NA
      
      tmpfile$chr<-gsub("chr","",tmpfile$CONTIG)
      colnames(tmpfile)[colnames(tmpfile)%in%c("START","END")]<-c("start","end")
      
      ## assign PAR1 and PAR2 as separate chromosomes
      tmpfile$chr[tmpfile$chr%in%c("X")&
                    tmpfile$start<=2781479]<-"PAR1"
      tmpfile$chr[tmpfile$chr%in%c("X")&
                    tmpfile$start>=155701383]<-"PAR2"
    }else{
      next
    }
    
    tmp.dt.a<-tmpfile[,c("chr","start","end","A"),with=FALSE]
    colnames(tmp.dt.a)[4]<-"CN"
    tmp.dt.a$sample_id<-subid
    tmp.dt.a$chr[tmp.dt.a$chr%in%c("X")]<-"Xa"
    tmp.dt.a$haplotype<-"A"
    
    tmp.dt.b<-tmpfile[,c("chr","start","end","B"),with=FALSE]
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
