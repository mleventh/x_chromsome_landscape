library(data.table)
library(glue)
library(optparse)

hypergeom_test<-function(x,m,n,k){
  # x: number of successes
  # m: number of successes in population
  # n: size of population
  # k: number of draws
  return(1-phyper(x-1,m,n-m,k))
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

option_list <- parse_args(OptionParser(
  usage = "%prog [options] callstat indir outdir",
  description="filter callstat file to hets",option_list=list(
    make_option(c("-v", "--verbose"), action="store_true", default=TRUE,
                help="Print extra output [default]"),
    make_option(c("-q", "--quietly"), action="store_false",
                dest="verbose", help="Print little output"),
    make_option(c("-c", "--cohort"), type="character", 
                help="cohort",
                default='OV'))))

## annotate segmentation files with the corrected copy number
cohort<-option_list$cohort ## abbreviation is typically a TCGA abbreviation

for(cohort in c(cohort)){
  #cohort<-"BRCA"
  print(cohort)
  
  ##purity and ploidy metadata file
  ov.pur.ploid<-fread(glue("{cohort}_review.tsv"))
  
  
  if(c("abs2_manual_review_ploidy")%in%colnames(ov.pur.ploid)){
    ov.pur.ploid$abs2_ploidy_WGS<-as.numeric(ov.pur.ploid$abs2_manual_review_ploidy)
    ov.pur.ploid$abs2_purity_WGS<-as.numeric(ov.pur.ploid$abs2_manual_review_purity)
  }
  
  confident.samples<-ov.pur.ploid[!is.na(ov.pur.ploid$abs2_purity_WGS)&
                                    !is.na(ov.pur.ploid$abs2_purity_WGS)]
  
  cohort.seg<-cohort
  
  ## results of haplotype phasing
  direc<-glue("{cohort}/AD_corrected_read_counts/")
  files<-dir(direc,pattern="*.txt")
  
  ##directory for segfiles
  seg.direc<-glue("/czdata/mleventh/TCGA_phase/{cohort.seg}/segfiles/")
  segfiles<-dir(seg.direc,pattern="*.tsv")
  filenames<-gsub(".tsv","",segfiles)
  
  collected.segs<-data.table()
  for(i in 1:length(segfiles)){
    #print(i)
    tmp.seg<-fread(paste0(seg.direc,segfiles[i]))
    tmp.seg$Chromosome<-gsub("23","X",tmp.seg$Chromosome)
    colnames(tmp.seg)<-gsub(".bp","",colnames(tmp.seg))
    
    if(length(grep(filenames[i],files))>0&
       filenames[i]%in%confident.samples$tumor_submitter_id){
      tmp.phase<-fread(paste0(direc,files[grep(filenames[i],files)]))
      
      tmp.phase$Chromosome<-gsub("chr","",tmp.phase$CONTIG)
      
      overlap.sites<-determine_anchor_overlap(tmp.phase,tmp.seg)
      
      tmp.seg$A<-NA
      tmp.seg$B<-NA
      tmp.seg$A_corr<-NA
      tmp.seg$B_corr<-NA
      
      for(j in unique(overlap.sites$rep2_idx)){
        
        tmp.ploid<-as.numeric(confident.samples$abs2_ploidy_WGS[
          confident.samples$tumor_submitter_id%in%
            filenames[i]])
        tmp.pur<-as.numeric(confident.samples$abs2_purity_WGS[
          confident.samples$tumor_submitter_id%in%
            filenames[i]])
        tmp.seg$A_corr[overlap.sites$rep2_idx[
          overlap.sites$rep2_idx==j
        ]]<-mean(unlist(tmp.phase$A[overlap.sites$rep1_idx[
          overlap.sites$rep2_idx==j]]*(0.5*tmp.ploid+(1/tmp.pur)-1)-(1/tmp.pur)+1),na.rm=TRUE)
        tmp.seg$B_corr[overlap.sites$rep2_idx[
          overlap.sites$rep2_idx==j]]<-mean(unlist(tmp.phase$B[overlap.sites$rep1_idx[
            overlap.sites$rep2_idx==j]]*(0.5*tmp.ploid+(1/tmp.pur)-1)-(1/tmp.pur)+1),na.rm=TRUE)
        
        
        tmp.seg$A[overlap.sites$rep2_idx[
          overlap.sites$rep2_idx==j
        ]]<-mean(tmp.phase$A[overlap.sites$rep1_idx[
          overlap.sites$rep2_idx==j]],na.rm=TRUE)
        tmp.seg$B[overlap.sites$rep2_idx[
          overlap.sites$rep2_idx==j]]<-mean(tmp.phase$B[overlap.sites$rep1_idx[
            overlap.sites$rep2_idx==j]], na.rm=TRUE)
      }
      tmp.seg$sample_id<-filenames[i]
      
      collected.segs<-rbind(collected.segs,tmp.seg)
    }
  }


  dir.create(glue("{cohort}/AS_CN_analyze/"))
  write.table(collected.segs,glue(
    "{cohort}/AS_CN_analyze/CN_annotated_segfiles.txt"),
    sep='\t',quote=F,row.names=F)
}


