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
                default='PRAD'))))

cohort<-option_list$cohort

for(cohort in c(cohort)){
  
  chr.arms<-fread("/czdata/References/GRCh38/ChrArms.txt")
  x.chrom.lim<-chr.arms$right[chr.arms$label%in%c("chrXq")]
  
  if(file.exists(glue(
    "{cohort}/RNA_correct_phase/Xi_Xa_assign/{cohort}_segmental_X.txt"))){
  anno.list<-fread(glue(
    "{cohort}/RNA_correct_phase/Xi_Xa_assign/{cohort}_segmental_X.txt"))
  }else if(!cohort%in%c("PRAD","TGCT")){
    next
  }
  
  if(!cohort%in%c("PRAD","TGCT")){
    individ<-fread(paste0("TCGA_terra_metadata/",cohort,"_participant.tsv"))
    female.samples<-individ$submitter_id[individ$gender%in%c("female")]
    anno.list<-anno.list[gsub("-[0-9A-Z]+$","",
                              anno.list$sample_id)%in%female.samples,]
    direc.phase<-paste0(cohort,
                        "/AD_corrected_read_counts")
    file.phase<-dir(direc.phase)
    
    segcompile<-fread(glue(
      "{cohort}/RNA_correct_phase//CN_Xi_Xa_annotated_segments.txt"))
    
  }else if(cohort%in%c("PRAD","TGCT")){
    direc.phase<-paste0(cohort,"/AD_corrected_read_counts/")
    file.phase<-dir(direc.phase)
    segcompile<-fread(glue(
      "{cohort}/AS_CN_analyze/CN_annotated_segfiles.txt"))
  }
  
  segcompile$Chromosome<-gsub("chr","",segcompile$Chromosome)
  segcompile$A_new<-segcompile$A_corr
  segcompile$B_new<-segcompile$B_corr
  
  segcompile$A_new[segcompile$Chromosome%in%c("X")&
                     segcompile$active_x%in%c("B")]<-segcompile$B_corr[segcompile$Chromosome%in%c("X")&
                                                                         segcompile$active_x%in%c("B")]
  segcompile$B_new[segcompile$Chromosome%in%c("X")&
                     segcompile$inactive_x%in%c("A")]<-segcompile$A_corr[segcompile$Chromosome%in%c("X")&
                                                                           segcompile$inactive_x%in%c("A")]
  
  
  direc.rna.corr<-glue("/czlab/mleventh/TCGA_phase/{cohort}/RNA_correct_phase/DNA_CN/review/recover/")
  file.rna.corr<-dir(direc.rna.corr)
  
  ov.pur.ploid<-fread(glue("TCGA_terra_metadata/{cohort}.tsv"))
  
  if(c("abs2_manual_review_ploidy")%in%colnames(ov.pur.ploid)){
    ov.pur.ploid$abs2_ploidy_WGS<-as.numeric(ov.pur.ploid$abs2_manual_review_ploidy)
    ov.pur.ploid$abs2_purity_WGS<-as.numeric(ov.pur.ploid$abs2_manual_review_purity)
  }
  
  in.mat.a<-data.table()
  in.mat.b<-data.table()
  
  i<-1
  for(subid in unique(segcompile$sample_id)){
    print(subid)
    
    if(file.exists(paste0(direc.rna.corr,subid,"_RNA_phase.txt"))){
      tmpfile<-fread(paste0(direc.rna.corr,subid,"_RNA_phase.txt"),
                     select=c("chr","start","end","A_corr","B_corr",
                              "normalized_coverage"))
    }else if(file.exists(paste0(direc.phase,subid,"_AD_corrected_read_counts.txt"))){
      tmpfile<-fread(paste0(direc.phase,subid,"_AD_corrected_read_counts.txt"),
                     select =c("CONTIG","START","END","phased_AF",
                               "A","B","normalized_coverage"))
      tmpfile$chr<-gsub("chr","",tmpfile$CONTIG)
      colnames(tmpfile)[colnames(tmpfile)%in%c("START","END")]<-c("start","end")
      
      ov.pur.sample<-ov.pur.ploid[ov.pur.ploid$tumor_submitter_id%in%c(subid)]
      if(nrow(ov.pur.sample)>0){
        tmp.ploid<-as.numeric(ov.pur.sample$abs2_ploidy_WGS)
        tmp.pur<-as.numeric(ov.pur.sample$abs2_purity_WGS)
        corr.A<-unlist(tmpfile$A*(0.5*tmp.ploid+(1/tmp.pur)-1)-(1/tmp.pur)+1)
        corr.B<-unlist(tmpfile$B*(0.5*tmp.ploid+(1/tmp.pur)-1)-(1/tmp.pur)+1)
        
        if(cohort%in%c("OV_inocras")){
          tmpfile$A_corr<-corr.A
          tmpfile$B_corr<-corr.B
        }else if(individ$gender[individ$submitter_id%in%c(
          gsub("-[0-9A-Z]+$","",subid))]%in%c("female")){
          tmpfile$A_corr<-corr.A
          tmpfile$B_corr<-corr.B
        }else if(individ$gender[individ$submitter_id%in%c(
          gsub("-[0-9A-Z]+$","",subid))]%in%c("male")){
          norm.factor<-unique((
            tmpfile$normalized_coverage*tmpfile$phased_AF)/tmpfile$A)
          norm.factor<-norm.factor[!is.na(norm.factor)&!duplicated(norm.factor)]
          tmpfile$A_corr<-unlist((tmpfile$normalized_coverage/norm.factor[1])*(
            0.5*tmp.ploid+(1/tmp.pur)-1)-(1/tmp.pur)+1)
          tmpfile$B_corr<-NA
        }
      }else{
        next
      }
      
    }else{
      next
    }
    
    chrx.tmp<-tmpfile[tmpfile$chr%in%c("X"),]
    
    if(unique(segcompile$active_x[segcompile$sample_id%in%c(subid)])%in%c("A")){
      tmp.dt.a<-data.table(chrx.tmp[,c("chr","start","end","A_corr"),with=FALSE])
      colnames(tmp.dt.a)[4]<-subid
      
      tmp.dt.b<-data.table(chrx.tmp[,c("chr","start","end","B_corr"),with=FALSE])
      colnames(tmp.dt.b)[4]<-subid
      
      if(i==1){
        in.mat.a<-tmp.dt.a
        in.mat.b<-tmp.dt.b
        i<-i+1
      }else{
        in.mat.a<-merge(in.mat.a,tmp.dt.a,by=c("chr","start","end"),
                        all.x=TRUE,all.y=TRUE)
        in.mat.b<-merge(in.mat.b,tmp.dt.b,by=c("chr","start","end"),
                        all.x=TRUE,all.y=TRUE)
      }
      
    }else if(unique(segcompile$active_x[segcompile$sample_id%in%c(subid)])%in%c("B")){
      tmp.dt.a<-data.table(chrx.tmp[,c("chr","start","end","B_corr"),with=FALSE])
      colnames(tmp.dt.a)[4]<-subid
      
      tmp.dt.b<-data.table(chrx.tmp[,c("chr","start","end","A_corr"),with=FALSE])
      colnames(tmp.dt.b)[4]<-subid
      
      if(i==1){
        in.mat.a<-tmp.dt.a
        in.mat.b<-tmp.dt.b
        i<-i+1
      }else{
        in.mat.a<-merge(in.mat.a,tmp.dt.a,by=c("chr","start","end"),
                        all.x=TRUE,all.y=TRUE)
        in.mat.b<-merge(in.mat.b,tmp.dt.b,by=c("chr","start","end"),
                        all.x=TRUE,all.y=TRUE)
      }
    }
  }
  
  dir.create(glue("{cohort}/AS_CN_analyze/"))
  write.table(in.mat.a,glue(
    "{cohort}/AS_CN_analyze/Xa_allele_frac.txt"),
    sep='\t',quote=F,row.names=F)
  write.table(in.mat.b,glue(
    "{cohort}/AS_CN_analyze/Xi_allele_frac.txt"),
    sep='\t',quote=F,row.names=F)
}