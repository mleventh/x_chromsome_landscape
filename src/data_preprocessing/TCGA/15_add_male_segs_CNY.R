library(data.table)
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
                default='GBM'))))

cohort<-option_list$cohort
#sex<-option_list$sex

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

perc.true<-function(condition,perc.test=0.99){
  n.obs<-length(condition)
  n.true<-length(which(condition))
  
  perc.success<-n.true/n.obs
  
  if(n.obs>0){
    if(perc.success>=perc.test){
      res<-TRUE
    }else{
      res<-FALSE
    }
  }else{
    res<-FALSE
  }
  return(res)
}

## add males
## get x centromere location
cytoband<-fread("references/gBands.hg38.txt")
x.cent<-cytoband[cytoband$gieStain%in%c("acen")&cytoband$`#chrom`%in%c("chrX")]

cohort.list<-c(cohort)

for(cohort in cohort.list){
  chrt<-cohort
  print(chrt)
  if(file.exists(glue(
    "{cohort}/RNA_correct_phase/CN_Xi_Xa_annotated_segments.txt"))){
  segdat.copy.annotated<-fread(glue(
    "{cohort}/RNA_correct_phase/CN_Xi_Xa_annotated_segments.txt"))
  }else{
    segdat.copy.annotated<-fread(glue(
      "{cohort}/AS_CN_analyze/CN_annotated_segfiles.txt"))
  }
  segdat.copy.annotated.new<-segdat.copy.annotated
  participant.dat<-fread(paste0("TCGA_terra_metadata/",
                                cohort,"_participant.tsv"))
  male.samples<-participant.dat$submitter_id[
    participant.dat$gender%in%c("male")]
  
  segdat<-fread(glue(
    "{cohort}/AS_CN_analyze/CN_annotated_segfiles.txt"))

  ov.pur.ploid<-fread(glue("/czdata/mleventh/TCGA_terra_metadata/abs_review/{cohort}_review.tsv"))

  if(c("abs2_manual_review_ploidy")%in%colnames(ov.pur.ploid)){
    ov.pur.ploid$abs2_ploidy_WGS<-as.numeric(ov.pur.ploid$abs2_manual_review_ploidy)
    ov.pur.ploid$abs2_purity_WGS<-as.numeric(ov.pur.ploid$abs2_manual_review_purity)
  }
  ov.pur.ploid<-ov.pur.ploid[!is.na(ov.pur.ploid$abs2_purity_WGS)&
                               !is.na(ov.pur.ploid$abs2_ploidy_WGS)]
  ov.pur.ploid<-ov.pur.ploid[!duplicated(ov.pur.ploid$tumor_submitter_id)]
  
  segdat.male<-segdat[segdat$sample_id%in%ov.pur.ploid$tumor_submitter_id&
                        gsub("-[0-9A-Z]+$","",
                             segdat$sample_id)%in%male.samples]
  
  in.mat.a<-fread(glue("{cohort}/AS_CN_analyze/Xa_allele_frac_male.txt"))
  
  #remove PAR
  in.mat.a<-in.mat.a[in.mat.a$start>=2781479&in.mat.a$end<=155701383&
                       in.mat.a$end>=2781479&in.mat.a$start<=155701383,]
  
  na.bins<-c()
  for(i in 1:nrow(in.mat.a)){
    if(perc.true(in.mat.a[i,4:ncol(in.mat.a)]<=0.5,0.75)){
      na.bins<-c(na.bins,i)
    }
  }
  
  if(length(na.bins)>0){
    in.mat.a[na.bins,4:ncol(in.mat.a)]<-NA
  }
  
  direc.cny<-paste0("/czdata/mleventh/TCGA_phase/",cohort,"/segfiles/CNY")
  file.cny<-dir(direc.cny)
  
  for(samp in unique(segdat.male$sample_id)){
    
    tmp.pur<-ov.pur.ploid$abs2_purity_WGS[ov.pur.ploid$tumor_submitter_id%in%
                                            c(samp)]
    tmp.ploid<-ov.pur.ploid$abs2_ploidy_WGS[ov.pur.ploid$tumor_submitter_id%in%
                                              c(samp)]
    
    if(file.exists(paste0(direc.cny,"/",samp,".tsv"))){
      print(samp)
      seg.out<-fread(paste0(direc.cny,"/",samp,".tsv"))
      
      seg.out<-seg.out[seg.out$chrom%in%c("23")]
      seg.out$chrom<-as.character(seg.out$chrom)
      seg.out$chrom<-"X"
      seg.out$sample_id<-samp
      colnames(seg.out)[c(1,16,17,3)]<-c("Chromosome","Start","End","n_probes")
      seg.out$A<-NA
      seg.out$A_corr<-NA
      seg.out$B<-NA
      seg.out$B_corr<-NA
      seg.out$active_x<-"A"
      seg.out$inactive_x<-"B"
      seg.out$length<-abs(seg.out$Start-seg.out$End)
      
      overlap.sites<-determine_anchor_overlap(in.mat.a,seg.out)
      
      for(j in unique(overlap.sites$rep2_idx)){
        
        seg.out$A[overlap.sites$rep2_idx[
          overlap.sites$rep2_idx==j
        ]]<-mean(unlist(in.mat.a[overlap.sites$rep1_idx[
          overlap.sites$rep2_idx==j],samp,with=FALSE]),na.rm=TRUE)
        seg.out$A_corr<-seg.out$A
      }
      
      seg.out$mu.major<-seg.out$A
      segdat.auto<-segdat[!segdat$Chromosome%in%c("X")&
                            segdat$sample_id%in%c(samp),]
      segcombine<-rbind(segdat.auto,seg.out,fill=TRUE)
      
      segcombine$active_x<-"A"
      segcombine$inactive_x<-"B"
      
      segdat.copy.annotated.new<-rbind(segdat.copy.annotated.new,
                                       segcombine,fill=TRUE)
    }else{
      next
    }
  }
  
  dir.create(glue(
    "{cohort}/RNA_correct_phase/"))
  write.table(segdat.copy.annotated.new,
              glue(
                "{cohort}/RNA_correct_phase/CN_Xi_Xa_annotated_segments_withmale_phase.txt"),
              sep='\t',quote=F,row.names=F)
}
