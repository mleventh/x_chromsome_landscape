library(data.table)
library(igraph)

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

connected_component_calc <- function(in_df){
  footprint.edgelist <- in_df[, if (.N > 1) as.data.table(t(combn(dict, 2))), by = footprint_chr]
  
  if(nrow(footprint.edgelist)>0){
    setnames(footprint.edgelist, c("footprint_chr", "from", "to"))
  }else{
    footprint.edgelist<-data.table(footprint_chr="",from="",to="")
  }
  
  rearrange.edgelist<-in_df[,c("footprint_chr","dict","dict_rearrange"),
                                     with=FALSE]
  colnames(rearrange.edgelist)<-c("footprint_chr","from","to")
  
  in.edges<-rbind(footprint.edgelist[,c("from","to")],rearrange.edgelist[,c("from","to")])
  egraph<-graph_from_data_frame(in.edges,directed=FALSE)
  #cliques<-max_cliques(egraph)
  comp <- components(egraph,mode="strong")
  connected<-comp$membership
  
  return(connected)
}

complex.dt<-fread("X_chrom_deseq/complex_event_count_review_withmet_strict_subclonal.txt")

prev.cohort<-""

chr.arms<-fread("references/ChrArms.txt")
x.bound<-chr.arms$right[chr.arms$label%in%c("chrXp")]

dist.cut<-2e4
secondary.cut<-1e5
complex.dt.sort<-complex.dt[order(complex.dt$cohort),]
union.bkpts<-data.table()
count.bkpts<-data.table()
for(samp in unique(complex.dt.sort$sample_id)){
  print(samp)
  cohort<-complex.dt$cohort[complex.dt$sample_id%in%c(samp)]
  
  if(cohort!=prev.cohort){
    ## read CN segment
    classified.segs<-fread(paste0(
      "X_chrom_deseq/classified_segs/CN_segment_clonal_eval_",
      cohort,".txt"))
    footprint.bps<-fread(paste0(
      "Filtered_SV_tsv_111026/footprint_anno/permissive/",
      cohort,"_footprints.txt"))
    footprint.bps$start<-footprint.bps$footprint_min
    footprint.bps$end<-footprint.bps$footprint_max
    
  }
  
  samp.seg<-classified.segs[classified.segs$sample_id%in%c(samp),]
  samp.seg$End<-samp.seg$Start
  
  samp.seg[(samp.seg$clonal_A|samp.seg$subclonal_A)&(samp.seg$clonal_B|
                                                       samp.seg$subclonal_B),
           c("clonal_A","subclonal_A","clonal_B","subclonal_B")]<-FALSE
  
  samp.footprint<-footprint.bps[footprint.bps$individual%in%c(samp)]
  samp.footprint$footprint_chr<-paste0(samp.footprint$chr,":",samp.footprint$footprint)
  samp.footprint$dict_rearrange<-paste0(samp.footprint$individual,":",
                                        samp.footprint$chr_rearrange,":",
                                        samp.footprint$pos_rearrange)
  
  true.xa<-samp.seg[(samp.seg$active_x%in%c("A")&(samp.seg$clonal_A|
                                                    samp.seg$subclonal_A))|(samp.seg$active_x%in%c("B")&
                                                                              (samp.seg$clonal_B|samp.seg$subclonal_B))]
  
  true.xi<-samp.seg[(samp.seg$active_x%in%c("B")&(samp.seg$clonal_A|
                                                    samp.seg$subclonal_A))|(samp.seg$active_x%in%c("A")&
                                                                              (samp.seg$clonal_B|samp.seg$subclonal_B))]
  
  xi.break.overlap<-determine_anchor_overlap(true.xi,samp.footprint,max_gap=dist.cut)
  xa.break.overlap<-determine_anchor_overlap(true.xa,samp.footprint,max_gap=dist.cut)
  
  cn.change.xi<-true.xi[
    ,c("Chromosome","Start"),with=FALSE]
  cn.change.xi$breakpoint_phase<-"Xi"
  cn.change.xi$breakpoint_type<-"CN changepoint"
  colnames(cn.change.xi)[2]<-"breakpoint_position"
  cn.change.xi$footprint_min<-cn.change.xi$breakpoint_position
  cn.change.xi$footprint_max<-cn.change.xi$breakpoint_position
  
  cn.change.xa<-true.xa[
    ,c("Chromosome","Start"),with=FALSE]
  cn.change.xa$breakpoint_phase<-"Xa"
  cn.change.xa$breakpoint_type<-"CN changepoint"
  colnames(cn.change.xa)[2]<-"breakpoint_position"
  cn.change.xa$footprint_min<-cn.change.xa$breakpoint_position
  cn.change.xa$footprint_max<-cn.change.xa$breakpoint_position
  
  footprint.xi<-samp.footprint[unique(xi.break.overlap$rep2_idx),
                               c("chr","pos","str","footprint_min","footprint_max",
                                 "chr_rearrange","pos_rearrange","component",
                                 "footprint","footprint_chr","dict")]
  
  ## make edgelist of all breakpoints connected to footprint breakpoints,
  ## these will be phased to Xi
  connected<-connected_component_calc(samp.footprint)
  
  ## get components that overlap with Xi breakpoints
  cn.breaks.comp<-connected[names(connected)%in%footprint.xi$dict]
  all.comps<-connected[connected%in%cn.breaks.comp]
  
  ## return all breakpoints in these connected components
  rescue.breaks.xi<-samp.footprint[samp.footprint$dict%in%names(all.comps),
                                   c("chr","pos","str","footprint_min","footprint_max",
                                     "chr_rearrange","pos_rearrange","component",
                                     "footprint","footprint_chr","dict")]
  rescue.footprint.xi.unique<-rescue.breaks.xi[!rescue.breaks.xi$footprint_chr%in%
                                                 footprint.xi$footprint_chr&
                                                 rescue.breaks.xi$chr%in%
                                                 c("X")&
                                                 !duplicated(rescue.breaks.xi$footprint)]
  rescue.footprint.xi<-rescue.breaks.xi
 
  rescue.footprint.xi.unique$breakpoint_phase<-"Xi"
  rescue.footprint.xi.unique$breakpoint_type<-"rearrangement"
  colnames(rescue.footprint.xi.unique)[1]<-"Chromosome"
  colnames(rescue.footprint.xi.unique)[2]<-"breakpoint_position"
  colnames(rescue.footprint.xi.unique)[7]<-"rearrangement_position"
  
  ## test if rescued breakpoint is actually within a certain distance of
  ## CN breakpoints
  rescue.copy<-rescue.footprint.xi.unique
  rescue.copy$start<-rescue.copy$footprint_min
  rescue.copy$end<-rescue.copy$footprint_max

  rescue.break.overlap<-determine_anchor_overlap(true.xi,rescue.copy,
                                                 max_gap=secondary.cut)
  rescue.break.overlap.copy<-rescue.break.overlap
  if(nrow(rescue.break.overlap)>0){
    for(j in 1:nrow(rescue.break.overlap)){
      
      cn.test<-true.xi[rescue.break.overlap$rep1_idx[j],]
      homolog.a<-cn.test[cn.test$clonal_A|cn.test$subclonal_A,]
      homolog.b<-cn.test[cn.test$clonal_B|cn.test$subclonal_B,]
      
      altered.homolog<-ifelse(nrow(homolog.a)>0,"A","B")
      cn.prev<-samp.seg[which(samp.seg$Start%in%cn.test$Start)-1,]
      cn.diff<-cn.prev[[paste0(altered.homolog,"CN")]]-cn.test[[
        paste0(altered.homolog,"CN")]]
      if(cn.diff>0&rescue.copy$str[rescue.break.overlap$rep2_idx[j]]==1){
        rescue.break.overlap.copy<-rescue.break.overlap.copy[!rescue.break.overlap.copy$rep2_idx%in%
                                                     rescue.break.overlap$rep2_idx[j],]
      }else if(cn.diff<0&rescue.copy$str[rescue.break.overlap$rep2_idx[j]]==0){
        rescue.break.overlap.copy<-rescue.break.overlap.copy[!rescue.break.overlap.copy$rep2_idx%in%
                                                     rescue.break.overlap$rep2_idx[j],]
      }
    }
  }
  
  rescue.break.overlap<-rescue.break.overlap.copy
  
  rescue.footprint.xi<-rescue.footprint.xi[!rescue.footprint.xi$dict%in%
                                             rescue.copy$dict[unique(
                                               rescue.break.overlap$rep2_idx)]]
  
  footprint.xi.merge<-rbind(footprint.xi,rescue.footprint.xi)
  footprint.xi<-footprint.xi.merge[!duplicated(footprint.xi.merge)]
  
  footprint.xi$breakpoint_phase<-"Xi"
  footprint.xi$breakpoint_type<-"rearrangement"
  colnames(footprint.xi)[1]<-"Chromosome"
  colnames(footprint.xi)[2]<-"breakpoint_position"
  colnames(footprint.xi)[7]<-"rearrangement_position"
  
  footprint.xa<-samp.footprint[unique(xa.break.overlap$rep2_idx),
                               c("chr","pos","str","footprint_min","footprint_max",
                                 "chr_rearrange","pos_rearrange","component",
                                 "footprint","footprint_chr","dict")]
  
  ## get components that overlap with Xa
  cn.breaks.comp<-connected[names(connected)%in%footprint.xa$dict]
  all.comps<-connected[connected%in%cn.breaks.comp]
  
  ## return all breakpoints in these connected components
  rescue.breaks.xa<-samp.footprint[samp.footprint$dict%in%names(all.comps),
                                   c("chr","pos","str","footprint_min","footprint_max",
                                     "chr_rearrange","pos_rearrange","component",
                                     "footprint","footprint_chr","dict")]
  rescue.footprint.xa.unique<-rescue.breaks.xa[!rescue.breaks.xa$footprint_chr%in%
                                                 footprint.xa$footprint_chr&
                                                 rescue.breaks.xa$chr%in%
                                                 c("X")&
                                                 !duplicated(rescue.breaks.xa$footprint)]
  rescue.footprint.xa<-rescue.breaks.xa
  
  rescue.footprint.xa.unique$breakpoint_phase<-"Xa"
  rescue.footprint.xa.unique$breakpoint_type<-"rearrangement"
  colnames(rescue.footprint.xa.unique)[1]<-"Chromosome"
  colnames(rescue.footprint.xa.unique)[2]<-"breakpoint_position"
  colnames(rescue.footprint.xa.unique)[7]<-"rearrangement_position"
  
  ## exclude breaks within 1mb of CN transition
  rescue.copy<-rescue.footprint.xa.unique
  rescue.copy$start<-rescue.copy$footprint_min
  rescue.copy$end<-rescue.copy$footprint_max
  
  rescue.break.overlap<-determine_anchor_overlap(true.xa,rescue.copy,
                                                 max_gap=secondary.cut)
  
  rescue.break.overlap.copy<-rescue.break.overlap
  if(nrow(rescue.break.overlap)>0){
    for(j in 1:nrow(rescue.break.overlap)){
      
      cn.test<-true.xa[rescue.break.overlap$rep1_idx[j],]
      homolog.a<-cn.test[cn.test$clonal_A|cn.test$subclonal_A,]
      homolog.b<-cn.test[cn.test$clonal_B|cn.test$subclonal_B,]
      
      altered.homolog<-ifelse(nrow(homolog.a)>0,"A","B")
      cn.prev<-samp.seg[which(samp.seg$Start%in%cn.test$Start)-1,]
      cn.diff<-cn.prev[[paste0(altered.homolog,"CN")]]-cn.test[[
        paste0(altered.homolog,"CN")]]
      if(cn.diff>0&rescue.copy$str[rescue.break.overlap$rep2_idx[j]]==1){
        rescue.break.overlap.copy<-rescue.break.overlap.copy[!rescue.break.overlap.copy$rep2_idx%in%
                                                     rescue.break.overlap$rep2_idx[j],]
      }else if(cn.diff<0&rescue.copy$str[rescue.break.overlap$rep2_idx[j]]==0){
        rescue.break.overlap.copy<-rescue.break.overlap.copy[!rescue.break.overlap.copy$rep2_idx%in%
                                                     rescue.break.overlap$rep2_idx[j],]
      }
    }
  }
  rescue.break.overlap<-rescue.break.overlap.copy
  
  rescue.footprint.xa<-rescue.footprint.xa[!rescue.footprint.xa$dict%in%
                                             rescue.copy$dict[unique(
                                               rescue.break.overlap$rep2_idx)]]
  
  footprint.xa.merge<-rbind(footprint.xa,rescue.footprint.xa)
  footprint.xa<-footprint.xa.merge[!duplicated(footprint.xa.merge)]
  
  footprint.xa$breakpoint_phase<-"Xa"
  footprint.xa$breakpoint_type<-"rearrangement"
  colnames(footprint.xa)[1]<-"Chromosome"
  colnames(footprint.xa)[2]<-"breakpoint_position"
  colnames(footprint.xa)[7]<-"rearrangement_position"
  
  ## round up remaining X that could be phased with an autosomal change point
  remaining.x<-samp.footprint[!samp.footprint$dict%in%footprint.xi$dict&
                                !samp.footprint$dict%in%footprint.xa$dict&
                                samp.footprint$chr%in%c("X")&
                                samp.footprint$chr!=samp.footprint$chr_rearrange]
  remaining.auto<-samp.footprint[!samp.footprint$dict%in%footprint.xi$dict&
                                   !samp.footprint$dict%in%footprint.xa$dict&
                                   !samp.footprint$chr%in%c("X")&
                                   samp.footprint$chr_rearrange%in%c("X")&
                                   samp.footprint$chr!=samp.footprint$chr_rearrange]
  
  if(nrow(remaining.auto)>0){
    
    if(cohort!=prev.cohort){
      all.changepoint<-fread(paste0("X_chrom_deseq/classified_segs/all_chrom/CN_segment_clonal_eval_",
        cohort,".txt"))
    }
    
    all.changepoint[(all.changepoint$clonal_A|all.changepoint$subclonal_A)&(all.changepoint$clonal_B|
                                                                              all.changepoint$subclonal_B),
             c("clonal_A","subclonal_A","clonal_B","subclonal_B")]<-FALSE
    
    true.change<-all.changepoint[(all.changepoint$clonal_A|all.changepoint$clonal_B|
                                  all.changepoint$subclonal_A|all.changepoint$subclonal_B)&
                                   all.changepoint$sample_id%in%c(samp)&
                                   all.changepoint$Chromosome%in%remaining.x$chr_rearrange]
    
    changepoints<-determine_anchor_overlap(true.change,remaining.auto)
    
    footprint.x<-remaining.auto[unique(changepoints$rep2_idx),
                             c("chr","pos","str","footprint_min","footprint_max",
                               "chr_rearrange","pos_rearrange","component",
                               "footprint","footprint_chr","dict")]
    
    cn.breaks.comp<-connected[names(connected)%in%footprint.x$dict]
    all.comps<-connected[connected%in%cn.breaks.comp]
    
    ## return all breakpoints in these connected components
    rescue.breaks.x<-samp.footprint[samp.footprint$dict%in%names(all.comps),
                                     c("chr","pos","str","footprint_min","footprint_max",
                                       "chr_rearrange","pos_rearrange","component",
                                       "footprint","footprint_chr","dict")]
    rescue.footprint.x.unique<-rescue.breaks.x[!rescue.breaks.x$footprint_chr%in%
                                                   footprint.x$footprint_chr&
                                                   rescue.breaks.x$chr%in%
                                                   c("X")&
                                                   !duplicated(rescue.breaks.x$footprint)]
    rescue.footprint.x<-rescue.breaks.x
    
    rescue.footprint.x.unique$breakpoint_phase<-"Unphased"
    rescue.footprint.x.unique$breakpoint_type<-"rearrangement"
    colnames(rescue.footprint.x.unique)[1]<-"Chromosome"
    colnames(rescue.footprint.x.unique)[2]<-"breakpoint_position"
    colnames(rescue.footprint.x.unique)[7]<-"rearrangement_position"
    
    rescue.copy<-rescue.footprint.x.unique
    rescue.copy$start<-rescue.copy$footprint_min
    rescue.copy$end<-rescue.copy$footprint_max
    
    rescue.break.overlap<-determine_anchor_overlap(true.change,rescue.copy,
                                                   max_gap=secondary.cut)
    
    rescue.footprint.xi<-rescue.footprint.x[!rescue.footprint.x$dict%in%
                                               rescue.copy$dict[unique(
                                                 rescue.break.overlap$rep2_idx)]]
    
    footprint.x.merge<-rbind(footprint.x,rescue.footprint.x)
    footprint.x<-footprint.x.merge[!duplicated(footprint.x.merge)]
    
    footprint.x$breakpoint_phase<-"Unphased"
    footprint.x$breakpoint_type<-"rearrangement"
    colnames(footprint.x)[1]<-"Chromosome"
    colnames(footprint.x)[2]<-"breakpoint_position"
    colnames(footprint.x)[7]<-"rearrangement_position"
  }else{
    footprint.x<-data.table()
    rescue.footprint.x.unique<-data.table()
  }
  
  combined.bkpts<-rbind(cn.change.xi,cn.change.xa,footprint.xi,footprint.xa,
                        footprint.x,
                        fill=TRUE)
  
  combined.bkpts$sample_id<-samp
  combined.bkpts$cohort<-cohort
  
  unique.bkpts<-rbind(cn.change.xi,cn.change.xa,rescue.footprint.xa.unique,
                      rescue.footprint.xi.unique,
                      rescue.footprint.x.unique,fill=TRUE)
  
  combined.bkpts$chromothripsis_status<-"No complex alterations on Xa or Xi"
  unique.bkpts$chromothripsis_status<-"No complex alterations on Xa or Xi"
  
  unique.bkpts$sample_id<-samp
  unique.bkpts$cohort<-cohort
  
  unique.bkpts$xip_count<-length(which((unique.bkpts$breakpoint_phase%in%c("Xi")&
                                          unique.bkpts$footprint_min<x.bound&
                                          unique.bkpts$footprint_max<x.bound)))
  unique.bkpts$xiq_count<-length(which((unique.bkpts$breakpoint_phase%in%c("Xi")&
                                          unique.bkpts$footprint_min>x.bound&
                                          unique.bkpts$footprint_max>x.bound)))
  unique.bkpts$xap_count<-length(which((unique.bkpts$breakpoint_phase%in%c("Xa")&
                                          unique.bkpts$footprint_min<x.bound&
                                          unique.bkpts$footprint_max<x.bound)))
  unique.bkpts$xaq_count<-length(which((unique.bkpts$breakpoint_phase%in%c("Xa")&
                                          unique.bkpts$footprint_min>x.bound&
                                          unique.bkpts$footprint_max>x.bound)))
  unique.bkpts$xp_unphased_count<-length(which((unique.bkpts$breakpoint_phase%in%c("Unphased")&
                                          unique.bkpts$footprint_min<x.bound&
                                          unique.bkpts$footprint_max<x.bound)))
  unique.bkpts$xq_unphased_count<-length(which((unique.bkpts$breakpoint_phase%in%c("Unphased")&
                                          unique.bkpts$footprint_min>x.bound&
                                          unique.bkpts$footprint_max>x.bound)))
  
  if(nrow(unique.bkpts)>0){
    if((all(unique.bkpts$xap_count>=3)|all(unique.bkpts$xaq_count>=3))&
       (all(unique.bkpts$xip_count>=3)|all(unique.bkpts$xiq_count>=3))){
      unique.bkpts$chromothripsis_status<-"Complex alterations on Xa and Xi"
      combined.bkpts$chromothripsis_status<-"Complex alterations on Xa and Xi"
    }else if(all(unique.bkpts$xap_count>=3)|all(unique.bkpts$xaq_count>=3)){
      unique.bkpts$chromothripsis_status<-"Complex alterations on Xa"
      combined.bkpts$chromothripsis_status<-"Complex alterations on Xa"
    }else if(all(unique.bkpts$xip_count>=3)|all(unique.bkpts$xiq_count>=3)){
      unique.bkpts$chromothripsis_status<-"Complex alterations on Xi"
      combined.bkpts$chromothripsis_status<-"Complex alterations on Xi"
    }else if(all(unique.bkpts$xip_count+unique.bkpts$xap_count+unique.bkpts$xp_unphased_count>=5)|
             all(unique.bkpts$xiq_count+unique.bkpts$xaq_count+unique.bkpts$xq_unphased_count>=5)){
      unique.bkpts$chromothripsis_status<-"Complex alterations on Xa or Xi"
      combined.bkpts$chromothripsis_status<-"Complex alterations on Xa or Xi"
    }
  }else{
    tmp.dt<-data.table(sample_id=samp,cohort=cohort,xip_count=0,xiq_count=0,xaq_count=0,
                       xap_count=0,xp_unphased_count=0,xq_unphased_count=0,
                       chromothripsis_status="No complex alterations on Xa or Xi")
    unique.bkpts<-rbind(unique.bkpts,tmp.dt,fill=TRUE)
  }
  
  union.bkpts<-rbind(union.bkpts,combined.bkpts)
  count.bkpts<-rbind(count.bkpts,unique.bkpts,fill=TRUE)
  
  prev.cohort<-cohort
}

## get correct chromothripsis classifications
dir.create("X_chrom_deseq/TCGA_breakpoints/")
write.table(union.bkpts,"X_chrom_deseq/TCGA_breakpoints/TCGA_CN_verified_breakpoints_rescue_stricter_bp_strandinfo.txt",
            sep='\t',quote=F,row.names=F)

write.table(count.bkpts,"X_chrom_deseq/TCGA_breakpoints/TCGA_CN_verified_breakpoints_chromothripsis_classify_stricter_bp_strandinfo.txt",
            sep='\t',quote=F,row.names=F)
