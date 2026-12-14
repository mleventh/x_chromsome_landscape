library(data.table)
library(glue)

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


## rescue any breakpoint in manta that borders a copy number transition
cohort.list<-c("ACC","BLCA","LGG","BRCA","CESC","CHOL","CRC","ESCA","GBM",
               "HNSC","KICH","KIRC","KIRP","LIHC","LUAD","LUSC","DLBC","MESO",
               "OV","PAAD","PCPG","SARC","SKCM",
               "PRAD",
               "STAD",
               "TGCT","THYM","THCA","UCS",
               "UCEC","UVM")

for(cohort in cohort.list){
  print(cohort)
  bkpt.rescued<-data.table()
  prad.sv<-fread(paste0("Filtered_SV_tsv_111026/",
                        cohort,".new.merged.filtered.SV.tsv"))
  
  bkpt1<-prad.sv[,c("individual","chr1","str1","pos1","class",
                    "cluster_id","T_lenhomology","gene1",
                    "site1","fusion","SVTYPE_CLUSTERED",
                    "chr2","pos2", "CLUSTER","span")]
  colnames(bkpt1)[colnames(bkpt1)%in%c("chr1","str1","pos1",
                                       "gene1","site1","chr2","pos2")]<-c("chr","str","pos",
                                                                          "gene","site","chr_rearrange",
                                                                          "pos_rearrange")
  
  bkpt2<-prad.sv[,c("individual","chr2","str2","pos2","class",
                    "cluster_id","T_lenhomology","gene2",
                    "site2","fusion","SVTYPE_CLUSTERED",
                    "chr1","pos1","CLUSTER","span")]
  colnames(bkpt2)[colnames(bkpt2)%in%c("chr2","str2","pos2",
                                       "gene2","site2","chr1","pos1")]<-c("chr","str","pos",
                                                                          "gene","site","chr_rearrange",
                                                                          "pos_rearrange")
  bkpt.format<-rbind(bkpt1,bkpt2)
  
  bkpt.format$valid_rearrangement<-TRUE
  
  individ<-fread(paste0("TCGA_terra_metadata/",cohort,"_participant.tsv"))
  segdat<-fread(glue(
      "{cohort}/AS_CN_analyze/CN_annotated_segfiles.txt"))
  
  
  segdat$Chromosome<-gsub("chr","",segdat$Chromosome)
  total<-length(unique(segdat$sample_id))
  
  if(cohort%in%c("UCEC","UCS","CESC","OV")){
    seg.assign<-fread(glue(
      "{cohort}/RNA_correct_phase/CN_Xi_Xa_annotated_segments.txt"))
  }else{
   
    if(file.exists(glue(
      "{cohort}/RNA_correct_phase/CN_Xi_Xa_annotated_segments_withmale_phase.txt"))){
      
      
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
  
  for(samp in unique(bkpt.format$individual)){
    print(samp)
    tmpdat<-seg.assign[seg.assign$sample_id%in%c(samp),]
    tmpdat<-tmpdat[!is.na(tmpdat$active_x),]
    tmpdat<-tmpdat[order(tmpdat$Start),]
    
    if(cohort%in%c("TGCT")){
      tmpdat<-tmpdat[!(tmpdat$sample_id%in%c("TCGA-2G-AAKD-01A")&
                         tmpdat$Chromosome%in%c("X")&
                         tmpdat$Start==116802000&
                         tmpdat$End==116907999)]
      tmpdat<-tmpdat[(!is.na(tmpdat$ocn)&!is.na(tmpdat$tcn.1.XY.float))]
    }
    
    if(cohort%in%c("PRAD")){
      tmpdat<-tmpdat[!(tmpdat$sample_id%in%c("TCGA-EJ-7315-01A")&
                         tmpdat$Chromosome%in%c("X")&
                         tmpdat$Start==70812000&
                         tmpdat$End==151235999)]
      tmpdat<-tmpdat[!(tmpdat$sample_id%in%c("TCGA-EJ-7783-01A")&
                                 tmpdat$Chromosome%in%c("X")&
                                 tmpdat$Start==44012000&
                         tmpdat$End==143517999)]
      
      tmpdat<-tmpdat[!(tmpdat$sample_id%in%c("TCGA-2A-A8W1-01A")&
                         tmpdat$Chromosome%in%c("X")&
                         tmpdat$Start==15828000&
                         tmpdat$End==152185999)]
      
      tmpdat<-tmpdat[!(tmpdat$sample_id%in%c("TCGA-4L-AA1F-01A")&
                         tmpdat$Chromosome%in%c("X")&
                         tmpdat$Start==44426000&
                         tmpdat$End==121109999)]
      
      tmpdat<-tmpdat[!(tmpdat$sample_id%in%c("TCGA-EJ-5524-01A")&
                         tmpdat$Chromosome%in%c("X")&
                         tmpdat$Start==6242000&
                         tmpdat$End==117649999)]
      
    }
    
    if(cohort%in%c("UCEC")){
      tmpdat<-tmpdat[!(tmpdat$sample_id%in%c("TCGA-B5-A5OE-01A")&
                         tmpdat$Chromosome%in%c("1")&
                         tmpdat$Start==770000&
                         tmpdat$End==22087999)]
      
      tmpdat<-tmpdat[!(tmpdat$sample_id%in%c("TCGA-BK-A26L-01A")&
                         tmpdat$Chromosome%in%c("1")&
                         tmpdat$Start==786000&
                         tmpdat$End==156833999)]
    }
    
    tmpdat$cohort<-cohort
    tmpdat$round_A<-round(tmpdat$A_corr)
    tmpdat$round_B<-round(tmpdat$B_corr)
    tmpdat[,"next_round_A":=data.table::shift(round_A,n=-1),by=c("Chromosome")]
    tmpdat[,"next_round_B":=data.table::shift(round_B,n=-1),by=c("Chromosome")]
    tmpdat[,"Start_next":=data.table::shift(Start,n=-1),by=c("Chromosome")]
    
    tmpdat$next_round_A[is.na(tmpdat$next_round_A)]<-tmpdat$round_A[
      is.na(tmpdat$next_round_A)]
    tmpdat$next_round_B[is.na(tmpdat$next_round_B)]<-tmpdat$round_B[
      is.na(tmpdat$next_round_B)]
    
    tmpdat$A_diff<-abs(tmpdat$next_round_A-tmpdat$round_A)
    tmpdat$B_diff<-abs(tmpdat$next_round_B-tmpdat$round_B)
    
    changepoints<-tmpdat[tmpdat$A_diff!=0|tmpdat$B_diff!=0]
    
    change.df<-data.table(chr=changepoints$Chromosome,start=changepoints$End,
                          end=changepoints$Start_next)
    
    bkpt.interest<-bkpt.format[bkpt.format$individual%in%c(samp),]
    bkpt.interest$start<-bkpt.interest$pos
    bkpt.interest$end<-bkpt.interest$pos
    
    ## try to recover with manta
    if(file.exists(paste0("/czdata/mleventh/TCGA_phase/",cohort,"/manta_outs/",
                          samp,".tsv"))){
      manta.file<-fread(paste0("/czdata/mleventh/TCGA_phase/",cohort,"/manta_outs/",
                               samp,".tsv"))
      manta.x.som<-manta.file#[manta.file$somatic==1]
      manta.x.som$chr1[manta.x.som$chr1%in%c(23)]<-"X"
      manta.x.som$chr2[manta.x.som$chr2%in%c(23)]<-"X"
      manta.x.som$chr1[manta.x.som$chr1%in%c(24)]<-"Y"
      manta.x.som$chr2[manta.x.som$chr2%in%c(24)]<-"Y"
      
      manta.bkpt1<-manta.x.som[,c("individual","chr1","str1","pos1","class",
                                  "gene1",
                                  "site1","fusion",
                                  "chr2","pos2", "span")]
      colnames(manta.bkpt1)[colnames(manta.bkpt1)%in%c("chr1","str1","pos1",
                                                       "gene1","site1","chr2","pos2")]<-c("chr","str","pos",
                                                                                          "gene","site","chr_rearrange",
                                                                                          "pos_rearrange")
      
      manta.bkpt2<-manta.x.som[,c("individual","chr2","str2","pos2","class",
                                  "gene2",
                                  "site2","fusion",
                                  "chr1","pos1","span")]
      colnames(manta.bkpt2)[colnames(manta.bkpt2)%in%c("chr2","str2","pos2",
                                                       "gene2","site2","chr1","pos1")]<-c("chr","str","pos",
                                                                                          "gene","site","chr_rearrange",
                                                                                          "pos_rearrange")
      manta.bkpt.format<-rbind(manta.bkpt1,manta.bkpt2)
      manta.bkpt.format$start<-manta.bkpt.format$pos
      manta.bkpt.format$end<-manta.bkpt.format$pos
      
      manta.bkpt.format$dict<-paste0(manta.bkpt.format$chr,":",manta.bkpt.format$pos)
      manta.bkpt.format$dict_rearrange<-paste0(manta.bkpt.format$chr_rearrange,":",manta.bkpt.format$pos_rearrange)
      
      ## see if manta breakpoints are within 10kb of CN changepoints
      change.bp<-determine_anchor_overlap(change.df,manta.bkpt.format,max_gap=1e4)
      
      match.bp<-determine_anchor_overlap(manta.bkpt.format,bkpt.interest,max_gap=1e4)
      
      rescue.bp<-change.bp[!change.bp$rep2_idx%in%match.bp$rep1_idx,]
      
      rescued<-manta.bkpt.format[unique(rescue.bp$rep2_idx),]
      
      rescued.all<-manta.bkpt.format[manta.bkpt.format$dict%in%rescued$dict|
                                       manta.bkpt.format$dict%in%rescued$dict_rearrange]
      
      ## test if the rearrangement is in the breakpoint list, and label
      rescued.copy1<-rescued.all
      rescued.copy2<-rescued.all
      rescued.copy2$start<-rescued.copy2$pos_rearrange
      rescued.copy2$end<-rescued.copy2$pos_rearrange
      rescued.copy2$chr<-rescued.copy2$chr_rearrange
      
      overlap.rearr<-determine_anchor_overlap(rescued.copy1,bkpt.interest)
      
      rescued.all$valid_rearrangement<-TRUE
      rescued.all$valid_rearrangement[overlap.rearr$rep1_idx]<-FALSE
      
      overlap.rearr<-determine_anchor_overlap(rescued.copy2,bkpt.interest)
      rescued.all$valid_rearrangement[overlap.rearr$rep1_idx]<-FALSE
      
      bkpt.rescued<-rbind(bkpt.rescued,bkpt.interest,fill=TRUE)
      bkpt.rescued<-rbind(bkpt.rescued,rescued.all[rescued.all$valid_rearrangement,],fill=TRUE)
    }else{
      bkpt.rescued<-rbind(bkpt.rescued,bkpt.interest,fill=TRUE)
    }
  }
  
  dir.create("Filtered_SV_tsv_111026/manta_rescue/")
  write.table(bkpt.rescued,paste0(
    "Filtered_SV_tsv_111026/manta_rescue/",
    cohort,"_breakpoints_manta_rescue.txt"),sep='\t',quote=F,row.names=F)
}
