library(data.table)
library(ggplot2)
library(glue)
library(optparse)

option_list <- parse_args(OptionParser(
  usage = "%prog [options] callstat indir outdir",
  description="filter callstat file to hets",option_list=list(
    make_option(c("-v", "--verbose"), action="store_true", default=TRUE,
                help="Print extra output [default]"),
    make_option(c("-q", "--quietly"), action="store_false",
                dest="verbose", help="Print little output"),
    make_option(c("-c", "--cohort"), type="character", 
                help="cohort",
                default='THCA'))))

cohort<-option_list$cohort

invert.pur<-function(df,in.pur,in.ploid){
  ## returns allelic CN with RNA corrections in place (ensures correct phasing)
  ## df:data frame with corrected purity and ploidy A_corr and B_corr
  ## in.pur: input purity
  ## in.ploid: input ploidy
  
  if(length(in.pur)>1){
  }
  return.A<-(df$A_corr+(1/as.numeric(
    in.pur))-1)/(
      0.5*as.numeric(in.ploid)+((
        1/as.numeric(in.pur))-1))
  return.B<-(df$B_corr+(1/as.numeric(
    in.pur))-1)/(
      0.5*as.numeric(in.ploid)+((
        1/as.numeric(in.pur))-1))
  
  df$ACN<-return.A
  df$BCN<-return.B
  
  return(df)
}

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

# cohort.list<-c("ACC","BLCA","LGG","BRCA","CESC","CHOL","CRC","ESCA","GBM",
#                "HNSC","KICH","KIRC","KIRP","LIHC","LUAD","LUSC","DLBC","MESO",
#                "OV","PAAD","PCPG","SARC","SKCM","PRAD",
#                "STAD","TGCT","THYM","THCA","UCS","UCEC","UVM")

#cohort.list<-c("ACC","BRCA","LGG","UCEC")

chr.arms<-fread("/czdata/References/GRCh38/ChrArms.txt")
chr.arms.p<-chr.arms[grep("p",chr.arms$label),]

chrxp<-chr.arms[chr.arms$label%in%c("chrXp")]

complex.dt<-data.table()
classified.segs<-data.table()

for(cohort in c(cohort)){
  print(cohort)
  if(!cohort%in%c("OV_inocras")){
    individ<-fread(paste0("/czdata/mleventh/TCGA_terra_metadata/",cohort,"_participant.tsv"))
    segdat<-fread(glue(
      "/czlab/mleventh/TCGA_phase/{cohort}/AS_CN_analyze/review/recover/CN_annotated_segfiles.txt"))
    # segdat<-segdat[gsub("-01[A-Z]","",segdat$sample_id)%in%individ$submitter_id[
    #  individ$gender%in%c("female")]]
  }else{
    samp.sex<-"female"
    segdat<-fread(glue(
      "/czlab/mleventh/TCGA_phase/{cohort}/AS_CN_analyze/review/recover/CN_annotated_segfiles.txt"))
  }
  
  segdat$Chromosome<-gsub("chr","",segdat$Chromosome)
  total<-length(unique(segdat$sample_id))
  
  if(cohort%in%c("OV_inocras","UCEC","UCS","CESC","OV")){
    seg.assign<-fread(glue(
      "/czlab/mleventh/TCGA_phase/{cohort}/RNA_correct_phase/review/recover/CN_Xi_Xa_annotated_segments.txt"))
  }else{
    # seg.assign<-fread(glue(
    #   "/czlab/mleventh/TCGA_phase/{cohort}/RNA_correct_phase/CN_Xi_Xa_annotated_segments_male.txt"))
    if(file.exists(glue(
      "/czlab/mleventh/TCGA_phase/{cohort}/RNA_correct_phase/review/recover/CN_Xi_Xa_annotated_segments_withmale_phase.txt"))){
      
      
      seg.assign<-fread(glue(
        "/czlab/mleventh/TCGA_phase/{cohort}/RNA_correct_phase/review/recover/CN_Xi_Xa_annotated_segments_withmale_phase.txt"))
    }else{
      next
    }
    ## remove PARs
    seg.assign<-seg.assign[!(gsub("-01[A-Z]","",seg.assign$sample_id)%in%individ$submitter_id[
      individ$gender%in%c("male")]&(seg.assign$Start<2781479|
                                      seg.assign$End>155701383)
    )]
  }
  seg.assign$Chromosome<-gsub("chr","",seg.assign$Chromosome)
  
  chrt<-cohort
  ov.pur.ploid<-fread(glue("/czdata/mleventh/TCGA_terra_metadata/abs_review/{cohort}_review.tsv"))
  
  if(c("abs2_manual_review_ploidy")%in%colnames(ov.pur.ploid)){
    ov.pur.ploid$abs2_ploidy_WGS<-as.numeric(ov.pur.ploid$abs2_manual_review_ploidy)
    ov.pur.ploid$abs2_purity_WGS<-as.numeric(ov.pur.ploid$abs2_manual_review_purity)
  }
  
  
  for(samp in unique(seg.assign$sample_id)){
    print(samp)
    tmpdat<-seg.assign[seg.assign$sample_id%in%c(samp)#&
                       #seg.assign$Chromosome%in%c("X")
                       ,]
    tmpdat<-tmpdat[order(tmpdat$Start),]
    tmpdat$cohort<-chrt
    
    ## bring in the phased data
    if(file.exists(paste0(
      "/czlab/mleventh/TCGA_phase/",cohort,
      "/RNA_correct_phase/DNA_CN/review/recover/",samp,"_RNA_phase.txt"))){
      phase.in<-fread(paste0(
        "/czlab/mleventh/TCGA_phase/",cohort,
        "/RNA_correct_phase/DNA_CN/review/recover/",samp,"_RNA_phase.txt"))
      
      phase.in.auto<-fread(paste0("/czlab/mleventh/TCGA_phase/",
                                  cohort,"/AD_corrected_read_counts/refilter/",samp,
                                  "_AD_corrected_read_counts.txt"))
      colnames(phase.in.auto)[1:3]<-c("chr","start","end")
      phase.in.auto$chr<-gsub("chr","",phase.in.auto$chr)
      
      A.max<-pmax(phase.in.auto$A[!phase.in.auto$chr%in%c("X")],
                  phase.in.auto$B[!phase.in.auto$chr%in%c("X")],na.rm=TRUE)
      B.max<-pmin(phase.in.auto$A[!phase.in.auto$chr%in%c("X")],
                  phase.in.auto$B[!phase.in.auto$chr%in%c("X")],na.rm=TRUE)
      
      phase.in.auto$A[!phase.in.auto$chr%in%c("X")]<-A.max
      phase.in.auto$B[!phase.in.auto$chr%in%c("X")]<-B.max
      
      combine.phase<-rbind(phase.in,phase.in.auto[!phase.in.auto$chr%in%
                                                    c("X")],fill=TRUE)
    }else{
      combine.phase<-fread(paste0("/czlab/mleventh/TCGA_phase/",
                                  cohort,"/AD_corrected_read_counts/refilter/",samp,
                                  "_AD_corrected_read_counts.txt"))
      colnames(combine.phase)[1:3]<-c("chr","start","end")
      combine.phase$chr<-gsub("chr","",combine.phase$chr)
      
      A.max<-pmax(combine.phase$A[!combine.phase$chr%in%c("X")],
                  combine.phase$B[!combine.phase$chr%in%c("X")],na.rm=TRUE)
      
      B.max<-pmin(combine.phase$A[!combine.phase$chr%in%c("X")],
                  combine.phase$B[!combine.phase$chr%in%c("X")],na.rm=TRUE)
      
      combine.phase$A[!combine.phase$chr%in%c("X")]<-A.max
      combine.phase$B[!combine.phase$chr%in%c("X")]<-B.max
    }
    
    tmp.pur<-as.numeric(unique(ov.pur.ploid$abs2_purity_WGS[
      ov.pur.ploid$tumor_submitter_id%in%c(samp)]))
    tmp.pur<-tmp.pur[!is.na(tmp.pur)&!duplicated(tmp.pur)]
    if(length(tmp.pur)>1){
      tmp.pur<-tmp.pur[1]
    }
    tmp.ploid<-as.numeric(unique(ov.pur.ploid$abs2_ploidy_WGS[
      ov.pur.ploid$tumor_submitter_id%in%c(samp)]))
    tmp.ploid<-tmp.ploid[!is.na(tmp.ploid)&!duplicated(tmp.ploid)]
    
    if(length(tmp.ploid)>1){
      tmp.ploid<-tmp.ploid[1]
    }
    
    tmpdat.corrected<-invert.pur(tmpdat,tmp.pur,
                                 tmp.ploid)
    
    tmpdat.long<-tmpdat.corrected[tmpdat.corrected$length>1e6&
                                    !(tmpdat.corrected$Chromosome%in%c("X")&
                                        tmpdat.corrected$Start<2781479&
                                        tmpdat.corrected$End<2781479)&
                                    !(tmpdat.corrected$Chromosome%in%c("X")&
                                        tmpdat.corrected$End>155701383&
                                        tmpdat.corrected$Start>155701383),]
    ACN.vals<-pmax(tmpdat.long$ACN[!tmpdat.long$Chromosome%in%c("X")],
                   tmpdat.long$BCN[!tmpdat.long$Chromosome%in%c("X")],na.rm=TRUE)
    BCN.vals<-pmin(tmpdat.long$ACN[!tmpdat.long$Chromosome%in%c("X")],
                   tmpdat.long$BCN[!tmpdat.long$Chromosome%in%c("X")],na.rm=TRUE)
    
    tmpdat.long$ACN[!tmpdat.long$Chromosome%in%c("X")]<-ACN.vals
    tmpdat.long$BCN[!tmpdat.long$Chromosome%in%c("X")]<-BCN.vals
    
    tmpdat.long<-tmpdat.long[order(tmpdat.long$Chromosome,
                                   tmpdat.long$Start),]
    # tmpdat$round_A<-round(tmpdat$A_corr)
    # tmpdat$round_B<-round(tmpdat$B_corr)
    tmpdat.long[,"next_round_A":=data.table::shift(ACN),by=c("Chromosome")]
    tmpdat.long[,"next_round_B":=data.table::shift(BCN),by=c("Chromosome")]
    # tmpdat$next_round_A[is.na(tmpdat$next_round_A)]<-tmpdat$round_A[
    #   is.na(tmpdat$next_round_A)]
    # tmpdat$next_round_B[is.na(tmpdat$next_round_B)]<-tmpdat$round_B[
    #   is.na(tmpdat$next_round_B)]
    
    tmpdat.long$A_diff<-abs(tmpdat.long$next_round_A-tmpdat.long$ACN)
    tmpdat.long$B_diff<-abs(tmpdat.long$next_round_B-tmpdat.long$BCN)
    tmpdat.long$A_diff[is.na(tmpdat.long$A_diff)]<-0
    tmpdat.long$B_diff[is.na(tmpdat.long$B_diff)]<-0
    # in.dist.a<-tmpdat.long$A_diff[!is.na(tmpdat.long$A_diff)]
    # in.dist.b<-tmpdat.long$B_diff[!is.na(tmpdat.long$B_diff)]
    # 
    # clut.out<-mmclust(in.dist.a,in.dist.b)
    
    ## quantify delta and expected error bars
    #delta=alpha/(0.5\alpha\tau+(1-\alpha)
    
    delta<-(tmp.pur/(0.5*tmp.pur*tmp.ploid+(1-tmp.pur)))
    stderr.delta.a<-delta
    stderr.delta.b<-delta
    
    ## clonal segments
    tmpdat.sig<-tmpdat.long[(tmpdat.long$A_diff>=delta&
                               tmpdat.long$A_diff>stderr.delta.a)|
                              (tmpdat.long$B_diff>=delta&
                                 tmpdat.long$B_diff>stderr.delta.b)]
    
    ## determine subclonal changes that are real
    tmpdat.long$clonal_A<-FALSE
    tmpdat.long$clonal_B<-FALSE
    tmpdat.long$clonal_A[which(tmpdat.long$A_diff>=delta)]<-TRUE
    tmpdat.long$clonal_B[which(tmpdat.long$B_diff>=delta)]<-TRUE
    tmpdat.long$subclonal_A<-FALSE
    tmpdat.long$subclonal_B<-FALSE
    
    tmpdat.x<-tmpdat.long#[tmpdat.long$Chromosome%in%c("X"),]
    
    ## testing
    if(nrow(tmpdat.x)>0&!all(is.na(tmpdat.x$ACN))){
      for(i in 1:nrow(tmpdat.x)){
        test.dat<-tmpdat.x[i,]
        
        if(test.dat$clonal_A&test.dat$clonal_B){
          next
        }
        
        if(!test.dat$clonal_A&!is.na(test.dat$A_diff)&!is.na(test.dat$ACN)){
          median.cn<-median(unlist(test.dat[,c("ACN","next_round_A"),with=FALSE]),
                            na.rm=TRUE)
          seg.diffs<-abs(tmpdat.long$ACN-median.cn)
          small.diffs<-tmpdat.long[(seg.diffs<0.01|
                                      seg.diffs==min(seg.diffs[
                                        !tmpdat.long$Chromosome%in%c("X")],na.rm=TRUE))&
                                     !tmpdat.long$Chromosome%in%c("X")
                                   ,]
          background.seg<-small.diffs[small.diffs$length==max(
            small.diffs$length,na.rm=TRUE),]
          
          overlap.phase<-determine_anchor_overlap(background.seg,combine.phase)
          
          background.bins<-combine.phase[unique(overlap.phase$rep2_idx),]
          background.bins$mb_bin<-floor(seq(1,nrow(background.bins))/10)
          
          delta.bg.dist<-background.bins[,sqrt(var(A,na.rm=TRUE)),by=c("mb_bin")]
          
          idx<-2
          while(all(is.na(delta.bg.dist$V1))){
            next.diff<-sort(seg.diffs[
              !tmpdat.long$Chromosome%in%c("X")])[idx]
            
            small.diffs<-tmpdat.long[(seg.diffs<0.01|
                                        seg.diffs==next.diff)&
                                       !tmpdat.long$Chromosome%in%c("X")
                                     ,]
            background.seg<-small.diffs[small.diffs$length==max(
              small.diffs$length,na.rm=TRUE),]
            
            overlap.phase<-determine_anchor_overlap(background.seg,combine.phase)
            
            background.bins<-combine.phase[unique(overlap.phase$rep2_idx),]
            background.bins$mb_bin<-floor(seq(1,nrow(background.bins))/10)
            
            delta.bg.dist<-background.bins[,sqrt(var(A,na.rm=TRUE)),by=c("mb_bin")]
            idx<-idx+1
            
          }
          
          ecdf.fx<-ecdf(delta.bg.dist$V1)
          ecdf.res<-1-ecdf.fx(test.dat$A_diff)
          
          if(ecdf.res<0.01){
            tmpdat.x$subclonal_A[i]<-TRUE
          }
        }
        
        if(!test.dat$clonal_B&!is.na(test.dat$B_diff)&!is.na(test.dat$BCN)&
           gsub("-[0-9A-Z]+$","",test.dat$sample_id)%in%individ$submitter_id[
             individ$gender%in%c("female")
           ]){
          median.cn<-median(unlist(test.dat[,c("BCN","next_round_B"),with=FALSE]),
                            na.rm=TRUE)
          seg.diffs<-abs(tmpdat.long$BCN-median.cn)
          small.diffs<-tmpdat.long[(seg.diffs<0.01|
                                      seg.diffs==min(seg.diffs[
                                        !tmpdat.long$Chromosome%in%c("X")],na.rm=TRUE))&
                                     !tmpdat.long$Chromosome%in%c("X")
                                   ,]
          background.seg<-small.diffs[small.diffs$length==max(
            small.diffs$length,na.rm=TRUE),]
          
          overlap.phase<-determine_anchor_overlap(background.seg,combine.phase)
          
          background.bins<-combine.phase[unique(overlap.phase$rep2_idx),]
          background.bins$mb_bin<-floor(seq(1,nrow(background.bins))/10)
          
          delta.bg.dist<-background.bins[,sqrt(var(B,na.rm=TRUE)),by=c("mb_bin")]
          
          ## try again if all are NA, take next closest segments
          idx<-2
          while(all(is.na(delta.bg.dist$V1))){
            next.diff<-sort(seg.diffs[
              !tmpdat.long$Chromosome%in%c("X")])[idx]
            
            small.diffs<-tmpdat.long[(seg.diffs<0.01|
                                        seg.diffs==next.diff)&
                                       !tmpdat.long$Chromosome%in%c("X")
                                     ,]
            background.seg<-small.diffs[small.diffs$length==max(
              small.diffs$length,na.rm=TRUE),]
            
            overlap.phase<-determine_anchor_overlap(background.seg,combine.phase)
            
            background.bins<-combine.phase[unique(overlap.phase$rep2_idx),]
            background.bins$mb_bin<-floor(seq(1,nrow(background.bins))/10)
            
            delta.bg.dist<-background.bins[,sqrt(var(B,na.rm=TRUE)),by=c("mb_bin")]
            idx<-idx+1
            
          }
          ecdf.fx<-ecdf(delta.bg.dist$V1)
          ecdf.res<-1-ecdf.fx(test.dat$B_diff)
          
          if(ecdf.res<0.01){
            tmpdat.x$subclonal_B[i]<-TRUE
          }
        }
      }
    }
    
    
    classified.segs<-rbind(classified.segs,tmpdat.x,fill=TRUE)
    
    # for(chrom in unique(tmpdat.x$Chromosome)){
    #   chrxp<-chr.arms.p[grep(chrom,chr.arms.p$label),]
    #   p.segs<-tmpdat.x[tmpdat.x$Start<chrxp$right]
    #   q.segs<-tmpdat.x[tmpdat.x$Start>chrxp$right]
    #   
    #   q.segs$clonal_A[1]<-FALSE
    #   q.segs$clonal_B[1]<-FALSE
    #   q.segs$subclonal_A[1]<-FALSE
    #   q.segs$subclonal_B[1]<-FALSE
    #   
    #   if(chrom%in%c("X")){
    #     xap.changes<-length(which((p.segs$active_x%in%c("A")&
    #                                  (p.segs$clonal_A|p.segs$subclonal_A)
    #     )|(
    #       p.segs$active_x%in%c("B")&
    #         (p.segs$clonal_B|p.segs$subclonal_B)#[tmpdat.long$Start<chrxp$right]
    #     )))
    #     xip.changes<-length(which((p.segs$inactive_x%in%c("A")&
    #                                  (p.segs$clonal_A|p.segs$subclonal_A)
    #     )|(
    #       p.segs$inactive_x%in%c("B")&
    #         (p.segs$clonal_B|p.segs$subclonal_B)
    #     )))
    #     xaq.changes<-length(which((q.segs$active_x%in%c("A")&
    #                                  (q.segs$clonal_A|q.segs$subclonal_A)
    #     )|(
    #       q.segs$active_x%in%c("B")&
    #         (q.segs$clonal_B|q.segs$subclonal_B)
    #     )))
    #     xiq.changes<-length(which((q.segs$inactive_x%in%c("A")&
    #                                  (q.segs$clonal_A|q.segs$subclonal_A)
    #     )|(
    #       q.segs$inactive_x%in%c("B")&
    #         (q.segs$clonal_B|q.segs$subclonal_B)
    #     )))
    #     
    #     tmp.dt<-data.table(sample_id=samp,cohort=chrt,xap.changes=xap.changes,
    #                        xaq.changes=xaq.changes,xip.changes=xip.changes,
    #                        xiq.changes=xiq.changes,chrom=chrom,
    #                        complex_category="No complex alterations on Xa or Xi")
    #     if((xaq.changes>=3|xap.changes>=3)&(xiq.changes>=3|xip.changes>=3)){
    #       tmp.dt$complex_category<-"Complex alterations on Xa and Xi"
    #     }else if(xaq.changes>=3|xap.changes>=3){
    #       tmp.dt$complex_category<-"Complex alterations on Xa"
    #     }else if(xiq.changes>=3|xip.changes>=3){
    #       tmp.dt$complex_category<-"Complex alterations on Xi"
    #     }
    #   }else{
    #     xap.changes<-length(which(((p.segs$clonal_A|p.segs$subclonal_A)
    #     )))
    #     xip.changes<-length(which(((p.segs$clonal_A|p.segs$subclonal_A)
    #     )))
    #     xaq.changes<-length(which(((q.segs$clonal_A|q.segs$subclonal_A)
    #     )))
    #     xiq.changes<-length(which(((q.segs$clonal_A|q.segs$subclonal_A)
    #     )))
    #     
    #     tmp.dt<-data.table(sample_id=samp,cohort=chrt,xap.changes=xap.changes,
    #                        xaq.changes=xaq.changes,xip.changes=xip.changes,
    #                        chrom=chrom,
    #                        xiq.changes=xiq.changes,
    #                        complex_category="No complex alterations on A or B")
    #     if((xaq.changes>=3|xap.changes>=3)&(xiq.changes>=3|xip.changes>=3)){
    #       tmp.dt$complex_category<-paste0("Complex alterations on ",chrom," A and B")
    #     }else if(xaq.changes>=3|xap.changes>=3){
    #       tmp.dt$complex_category<-paste0("Complex alterations on ",chrom," A")
    #     }else if(xiq.changes>=3|xip.changes>=3){
    #       tmp.dt$complex_category<-paste0("Complex alterations on ",chrom," B")
    #     }
    #   }
    #   complex.dt<-rbind(complex.dt,tmp.dt,fill=TRUE)
    # }
  }
  dir.create("/czlab/mleventh/TCGA_phase/X_chrom_deseq/recover/classified_segs/all_chrom/")
  dir.create("/czlab/mleventh/TCGA_phase/X_chrom_deseq/recover/all_chrom_thrip/")
  # write.table(complex.dt,paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/recover/all_chrom_thrip/complex_event_count_review_withmet_strict_",
  #                               cohort,"_subclonal.txt"),
  #             sep='\t',quote=F,row.names=F)
  
  write.table(classified.segs,paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/recover/august_update/classified_segs/all_chrom/CN_segment_clonal_eval_",
                                     cohort,".txt"),
              sep='\t',quote=F,row.names=F)
}



## merge per-cohort res
# cohort.files<-dir("/czlab/mleventh/TCGA_phase/X_chrom_deseq/recover/",
#                   pattern="_subclonal.txt")
# 
# complex.dt<-data.table()
# for(i in 1:length(cohort.files)){
#   tmp.file<-fread(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/recover/",
#                   cohort.files[i]))
#   complex.dt<-rbind(complex.dt,tmp.file)
# }
# 
# write.table(complex.dt,paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/recover/complex_event_count_review_withmet_strict_subclonal.txt"),
#             sep='\t',quote=F,row.names=F)
# prev.res<-fread("/czlab/mleventh/TCGA_phase/X_chrom_deseq/recover/complex_event_count_review_withmet_strict.txt")
# #diagnostic
# complex.dt[complex.dt$sample_id%in%prev.res$sample_id[!grepl("No",prev.res$complex_category)]&complex.dt$cohort%in%c("UCS")&
#              grepl("No",complex.dt$complex_category)][order(complex.dt$sample_id[
#                complex.dt$sample_id%in%prev.res$sample_id[!grepl(
#                  "No",prev.res$complex_category)]&
#                  complex.dt$cohort%in%c("UCS")&
#                  grepl("No",complex.dt$complex_category)])]
# 
# prev.res[!prev.res$sample_id%in%complex.dt$sample_id[grepl("No",
#                   complex.dt$complex_category)]&prev.res$cohort%in%c("TGCT")&
#            !grepl("No",prev.res$complex_category)]
