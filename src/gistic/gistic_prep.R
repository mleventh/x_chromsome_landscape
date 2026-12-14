library(data.table)
library(ggplot2)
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
                default='BRCA'))))

cohort<-option_list$cohort

cohort<-c("ACC","BLCA","LGG","BRCA","CESC","CHOL","CRC","ESCA","GBM",
               "HNSC","KICH","KIRC","KIRP","LIHC","LUAD","LUSC","DLBC","MESO",
               "OV","PAAD","PCPG","SARC","SKCM",
               "PRAD",
               "STAD","TGCT","THYM","THCA","UCS","UCEC","UVM")

filtered.files<-fread("/czdata/mleventh/CGC_ref/TCGA_WGS_sample_decisions.tsv")
filtered.files.keep<-filtered.files[filtered.files$`Decision 1`%in%c("keep")]
## Xi gistic code
for(cohort in c(cohort)){
  # segcompile<-fread(glue(
  #   "/czlab/mleventh/TCGA_phase/{cohort}/RNA_correct_phase/CN_Xi_Xa_annotated_segments_male.txt"))
  # individ<-fread(paste0("TCGA_terra_metadata/",cohort,"_participant.tsv"))
  # segcompile<-segcompile[!gsub("-01[A-Z]","",
  #                              segcompile$sample_id)%in%individ$submitter_id[individ$gender%in%c("male")]]
  
  if(cohort%in%c("OV_inocras","OV","CESC","UCS","UCEC")){
  segcompile<-fread(glue(
    "/czlab/mleventh/TCGA_phase/{cohort}/RNA_correct_phase/review/recover/CN_Xi_Xa_annotated_segments.txt"))
  }else{
    segcompile<-fread(glue(
      "/czlab/mleventh/TCGA_phase/{cohort}/RNA_correct_phase/review/recover/CN_Xi_Xa_annotated_segments_withmale_phase.txt"))
  }

  #segcompile$A_new<-segcompile$mu.major+segcompile$mu.minor
  #segcompile$B_new<-segcompile$mu.major+segcompile$mu.minor
  segcompile$A_new<-segcompile$A_corr+segcompile$B_corr
  segcompile$B_new<-segcompile$A_corr+segcompile$B_corr
  
  segcompile<-segcompile[order(segcompile$sample_id,
                               segcompile$Chromosome,segcompile$Start,
                               segcompile$End),]
  segcompile<-segcompile[!duplicated(segcompile[,c("sample_id","Chromosome",
                                                   "Start","End")])&
                           segcompile$sample_id%in%filtered.files.keep$tumor_sample_id,]
  
  segcompile<-segcompile[segcompile$sample_id%in%
                           segcompile$sample_id[
                           segcompile$Chromosome%in%c("X")]]
  
  filt.sample<-c()
  if(cohort%in%c("PRAD","BLCA","UCEC")){
    for(sample in unique(segcompile$sample_id)){
      sample.sub<-segcompile[segcompile$sample_id%in%c(sample)]
      overlapping<-determine_anchor_overlap(sample.sub,sample.sub)
      multilap<-overlapping[overlapping$rep1_idx!=overlapping$rep2_idx,]
      
      if(nrow(multilap)>1){
        filt.sample<-c(filt.sample,sample)
      }
      
    }
    segcompile<-segcompile[!segcompile$sample_id%in%filt.sample,]
  }
  
  
  if(cohort%in%c("TGCT")){
    segcompile<-segcompile[!(segcompile$sample_id%in%c("TCGA-2G-AAKD-01A")&
                             segcompile$Chromosome%in%c("X")&
                             segcompile$Start==116802000&
                             segcompile$End==116907999)]
  }
  
  if(cohort%in%c("PRAD")){
    segcompile<-segcompile[!(segcompile$sample_id%in%c("TCGA-EJ-7315-01A")&
                               segcompile$Chromosome%in%c("X")&
                               segcompile$Start==70812000&
                               segcompile$End==151235999)]
    segcompile<-segcompile[!(segcompile$sample_id%in%c("TCGA-EJ-7783-01A")&
                               segcompile$Chromosome%in%c("X")&
                               segcompile$Start==44012000&
                               segcompile$End==143517999)]
  }
  
  # segcompile[,"shiftend":=shift(End),by=c("sample_id","Chromosome")]
  # 
  # ## get rid of overlaps caused by inexplicable multiplication
  # segcompile$End[which(segcompile$End-segcompile$shiftend<0)-1]<-floor(
  #   segcompile$End[which(segcompile$End-segcompile$shiftend<0)-1]/10)
  #segcompile$B_new<-segcompile$B_corr
  
  segcompile$A_new[segcompile$Chromosome%in%c("X")&
                     segcompile$active_x%in%c("B")&
                     !is.na(segcompile$B_corr)]<-segcompile$B_corr[
                       segcompile$Chromosome%in%c("X")&
                         segcompile$active_x%in%c("B")&
                         !is.na(segcompile$B_corr)]*2
  segcompile$A_new[segcompile$Chromosome%in%c("X")&
                     segcompile$active_x%in%c("A")&
                     !is.na(segcompile$A_corr)]<-segcompile$A_corr[
                       segcompile$Chromosome%in%c("X")&
                         segcompile$active_x%in%c("A")&
                         !is.na(segcompile$A_corr)]*2
  
  segcompile$B_new[segcompile$Chromosome%in%c("X")&
                     segcompile$inactive_x%in%c("A")&
                     !is.na(segcompile$A_corr)]<-segcompile$A_corr[
                       segcompile$Chromosome%in%c("X")&
                         segcompile$inactive_x%in%c("A")&
                         !is.na(segcompile$A_corr)]*2
  segcompile$B_new[segcompile$Chromosome%in%c("X")&
                     segcompile$inactive_x%in%c("B")&
                     !is.na(segcompile$B_corr)]<-segcompile$B_corr[
                       segcompile$Chromosome%in%c("X")&
                         segcompile$inactive_x%in%c("B")&
                         !is.na(segcompile$B_corr)]*2
  
  # xa.segfile<-segcompile[,c("sample_id","Chromosome","Start","End",
  #                           "n_hets","A_new")]
  # # xa.segfile$A_new[xa.segfile$Chromosome%in%c("X")]<-xa.segfile$A_new[
  # #   xa.segfile$Chromosome%in%c("X")]*2
  # #xa.segfile$A_new[xa.segfile$A_new<=0]<-2
  # xa.segfile$A_new[xa.segfile$A_new<=0]<-min(xa.segfile$A_new[
  #   xa.segfile$A_new>0&xa.segfile$Chromosome%in%c("X")],na.rm=TRUE)
  # xa.segfile<-xa.segfile[!is.na(xa.segfile$A_new)]
  # #xa.segfile$A_new[is.na(xa.segfile$A_new)]<-2
  # 
  # xa.segfile$A_new<-log2(xa.segfile$A_new)-1
  # 
  # colnames(xa.segfile)<-c("Sample","Chromosome","Start",
  #                         "End","Num_Probes","Segment_Mean")
  # 
  # #xa.segfile$Chromosome<-paste0("chr",xa.segfile$Chromosome)
  # #xa.segfile$Chromosome[xa.segfile$Chromosome%in%c("X")]<-"23"
  # 
  # write.table(xa.segfile,paste0("TCGA_phase/",
  #                               cohort,"/gistic/gistic_ins/Xa_segfile.txt"),
  #             sep='\t',quote=F,row.names=F)
  
  ## remove an unexpected/mislabeled colorectal cancer
  if(cohort%in%c("CRC")){
    segcompile<-segcompile[!segcompile$sample_id%in%c("TCGA-AA-3664-01A")]
  }
  
  xi.segfile<-segcompile[,c("sample_id","Chromosome",
                            "Start","End",
                            "n_hets","B_new")]
  
  # xi.segfile$B_new[xa.segfile$Chromosome%in%c("X")]<-xi.segfile$B_new[
  #   xi.segfile$Chromosome%in%c("X")]*2
  # xi.segfile$B_new[xi.segfile$B_new<=0]<-2
  xi.segfile$B_new[xi.segfile$B_new<=0]<-min(xi.segfile$B_new[
    xi.segfile$B_new>0],na.rm=TRUE)
  xi.segfile<-xi.segfile[!is.na(xi.segfile$B_new)]
  xi.segfile$B_new<-log2(xi.segfile$B_new)-1
  colnames(xi.segfile)<-c("Sample","Chromosome","Start",
                          "End","Num_Probes","Segment_Mean")
  #xi.segfile$Chromosome[xi.segfile$Chromosome%in%c("X")]<-"23"
  
  #xi.segfile$Chromosome<-paste0("chr",xi.segfile$Chromosome)
  xi.segfile<-xi.segfile[!is.na(xi.segfile$Segment_Mean),]
  xi.segfile<-xi.segfile[!duplicated(xi.segfile),]
  
  xi.segfile<-xi.segfile[xi.segfile$Sample%in%xi.segfile$Sample[
    xi.segfile$Chromosome%in%c("X")]]
  #xi.segfile$Chromosome[xi.segfile$Chromosome%in%c("chrX")]<-"chr23"
  
  dir.create(paste0("../TCGA_phase/",
                    cohort,"/gistic/"))
  dir.create(paste0("../TCGA_phase/",
                    cohort,"/gistic/gistic_ins/"))
  dir.create(paste0("../TCGA_phase/",
                    cohort,"/gistic/gistic_outs/"))
  dir.create(paste0("../TCGA_phase/",
                    cohort,"/gistic/gistic_ins/review/"))
  dir.create(paste0("../TCGA_phase/",
                    cohort,"/gistic/gistic_outs/review/"))
  dir.create(paste0("../TCGA_phase/",
                    cohort,"/gistic/gistic_ins/review/recover/"))
  dir.create(paste0("../TCGA_phase/",
                    cohort,"/gistic/gistic_outs/review/recover/"))
  dir.create(paste0("../TCGA_phase/",
                    cohort,"/gistic/gistic_ins/review/recover/november_freeze/"))
  dir.create(paste0("../TCGA_phase/",
                    cohort,"/gistic/gistic_outs/review/recover/november_freeze/"))
  write.table(xi.segfile,paste0("../TCGA_phase/",
                                cohort,"/gistic/gistic_ins/review/recover/november_freeze/Xi_segfile.txt"),
              sep='\t',quote=F,row.names=F)
  
  ## male Xa

  # segcompile<-fread(glue(
  #   "/czlab/mleventh/TCGA_phase/{cohort}/RNA_correct_phase/CN_Xi_Xa_annotated_segments_male.txt"))
  # 
  # chrt<-cohort
  # bad.bins.sub<-bad.bins[bad.bins$cohort%in%c(chrt)]
  # 
  # if(cohort%in%c("UVM","GBM","BRCA")){
  #   individ<-fread(paste0("TCGA_terra_metadata/",cohort,"_participant.tsv"))
  #   segcompile$B_corr[gsub("-01[A-Z]","",
  #                          segcompile$sample_id)%in%individ$submitter_id[
  #                            individ$gender%in%c("male")
  #                          ]&
  #                       segcompile$Chromosome%in%c("X","chrX")]<-NA
  #   segcompile$A_corr[gsub("-01[A-Z]","",
  #                          segcompile$sample_id)%in%individ$submitter_id[
  #                            individ$gender%in%c("male")
  #                          ]&
  #                       segcompile$Chromosome%in%c("X","chrX")&
  #                       (segcompile$Start<2781479|
  #                          segcompile$End>155701383)]<-segcompile$A_corr[gsub("-01[A-Z]","",
  #                                                                             segcompile$sample_id)%in%individ$submitter_id[
  #                                                                               individ$gender%in%c("male")
  #                                                                             ]&
  #                                                                          segcompile$Chromosome%in%c("X","chrX")&
  #                                                                          (segcompile$Start<2781479|
  #                                                                             segcompile$End>155701383)]/2
  #   
  #   # segcompile$idx<-seq(1,nrow(segcompile))
  #   # bad.seg.overlap<-determine_anchor_overlap(segcompile,bad.bins.sub)
  #   # 
  #   # segcompile$A_corr[segcompile$idx%in%bad.seg.overlap$rep1_idx&
  #   #                     gsub("-01[A-Z]","",
  #   #                          segcompile$sample_id)%in%individ$submitter_id[
  #   #                            individ$gender%in%c("male")
  #   #                          ]]<-NA
  #   
  #   
  # }
  #segcompile$A_new<-segcompile$mu.major+segcompile$mu.minor
  #segcompile$B_new<-segcompile$mu.major+segcompile$mu.minor
  segcompile$A_new<-segcompile$A_corr+segcompile$B_corr
  segcompile$B_new<-segcompile$A_corr+segcompile$B_corr
  #segcompile$B_new<-segcompile$B_corr
  
  segcompile$A_new[segcompile$Chromosome%in%c("X")&
                     segcompile$active_x%in%c("B")&
                     !is.na(segcompile$B_corr)]<-segcompile$B_corr[
                       segcompile$Chromosome%in%c("X")&
                         segcompile$active_x%in%c("B")&
                         !is.na(segcompile$B_corr)]*2
  segcompile$A_new[segcompile$Chromosome%in%c("X")&
                     segcompile$active_x%in%c("A")&
                     !is.na(segcompile$A_corr)]<-segcompile$A_corr[
                       segcompile$Chromosome%in%c("X")&
                         segcompile$active_x%in%c("A")&
                         !is.na(segcompile$A_corr)]*2
  
  segcompile$B_new[segcompile$Chromosome%in%c("X")&
                     segcompile$inactive_x%in%c("A")&
                     !is.na(segcompile$A_corr)]<-segcompile$A_corr[
                       segcompile$Chromosome%in%c("X")&
                         segcompile$inactive_x%in%c("A")&
                         !is.na(segcompile$A_corr)]*2
  segcompile$B_new[segcompile$Chromosome%in%c("X")&
                     segcompile$inactive_x%in%c("B")&
                     !is.na(segcompile$B_corr)]<-segcompile$B_corr[
                       segcompile$Chromosome%in%c("X")&
                         segcompile$inactive_x%in%c("B")&
                         !is.na(segcompile$B_corr)]*2
  
  xa.segfile<-segcompile[,c("sample_id","Chromosome","Start","End",
                            "n_hets","A_new")]
  # xa.segfile$A_new[xa.segfile$Chromosome%in%c("X")]<-xa.segfile$A_new[
  #   xa.segfile$Chromosome%in%c("X")]*2
  #xa.segfile$A_new[xa.segfile$A_new<=0]<-2
  xa.segfile$A_new[xa.segfile$A_new<=0]<-min(xa.segfile$A_new[
    xa.segfile$A_new>0&xa.segfile$Chromosome%in%c("X")],na.rm=TRUE)
  xa.segfile<-xa.segfile[!is.na(xa.segfile$A_new)]
  
  ## get rid of regions where they are, in every sample, very low
  #xa.segfile[,"maxval":=max(A_new),by=c("sample_id","Chromosome","Start")]
  
  #xa.segfile$A_new[is.na(xa.segfile$A_new)]<-2
  
  xa.segfile$A_new<-log2(xa.segfile$A_new)-1
  median.hets<-median(xa.segfile$n_hets[!xa.segfile$Chromosome%in%c("X")],
                      na.rm=TRUE)
  
  xa.segfile$n_hets[xa.segfile$Chromosome%in%c("X")]<-median.hets
  xa.segfile<-xa.segfile[xa.segfile$sample_id%in%xa.segfile$sample_id[
    xa.segfile$Chromosome%in%c("X")]]
  
  colnames(xa.segfile)<-c("Sample","Chromosome","Start",
                          "End","Num_Probes","Segment_Mean")
  
  #xa.segfile$Chromosome<-paste0("chr",xa.segfile$Chromosome)
  #xa.segfile$Chromosome[xa.segfile$Chromosome%in%c("X")]<-"23"
  
  dir.create(paste0("../TCGA_phase/",cohort,"/gistic/gistic_outs/Xi/review/recover/"))
  dir.create(paste0("../TCGA_phase/",cohort,"/gistic/gistic_outs/Xa/review/recover/"))
  dir.create(paste0("../TCGA_phase/",cohort,"/gistic/gistic_outs/Xi/review/recover/november_freeze/"))
  dir.create(paste0("../TCGA_phase/",cohort,"/gistic/gistic_outs/Xa/review/recover/november_freeze/"))
  
  write.table(xa.segfile,paste0("../TCGA_phase/",
                                cohort,"/gistic/gistic_ins/review/recover/november_freeze/Xa_segfile.txt"),
              sep='\t',quote=F,row.names=F)
}