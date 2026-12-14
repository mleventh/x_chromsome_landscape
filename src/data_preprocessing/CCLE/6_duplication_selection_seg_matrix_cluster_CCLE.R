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
                default='CCLE_phase'))))

cohort<-option_list$cohort

## same as the TCGA version of the script, but without purity and ploidy estimates
for(cohort in c(cohort)){
  #cohort<-"BRCA"
  print(cohort)
  
  ## WGS segments downloaded from the public CCLE Q2 2026 resource
  segfile<-fread(glue("{cohort}/OmicsCNSegmentsWGS.csv"))
  
  ## metadata in from terra
  ov.pur.ploid<-fread(glue("{cohort}.tsv"))
  
  cohort.seg<-cohort
  direc<-glue("{cohort}/AD_corrected_read_counts/")
  files<-dir(direc,pattern="*.txt")

  # seg.direc<-glue("/czdata/mleventh/TCGA_phase/{cohort.seg}/segfiles/")
  # segfiles<-dir(seg.direc,pattern="*.tsv")
  # filenames<-gsub(".tsv","",segfiles)
  segfiles<-unique(segfile$ModelID)
  
  collected.segs<-data.table()
  for(i in 1:length(segfiles)){
    #print(i)
    tmp.seg<-segfile[segfile$ModelID%in%c(segfiles[i])]
    tmp.seg$Chromosome<-gsub("chr","",tmp.seg$Chrom)
    filenames<-ov.pur.ploid$cell_line_name_stripped[ov.pur.ploid$`entity:sample_id`%in%
                                             c(segfiles[i])]
    
    print(segfiles[i])
    print(filenames)
    if(length(which(ov.pur.ploid$`entity:sample_id`%in%
                                         c(segfiles[i])>0))){
      if(length(grep(paste0("^",filenames,"_"),files))>0){
        tmp.phase<-fread(paste0(direc,files[grep(paste0("^",filenames,"_"),files)]))
        
        tmp.phase$Chromosome<-gsub("chr","",tmp.phase$CONTIG)
        
        overlap.sites<-determine_anchor_overlap(tmp.phase[,c("Chromosome","START","END"),
                                                          with=FALSE],tmp.seg[,c("Chromosome","Start","End"),
                                                                              with=FALSE])
        
        tmp.seg$A<-NA
        tmp.seg$B<-NA
        tmp.seg$A_corr<-NA
        tmp.seg$B_corr<-NA
        
        for(j in unique(overlap.sites$rep2_idx)){
          
          tmp.seg$A[overlap.sites$rep2_idx[
            overlap.sites$rep2_idx==j
          ]]<-mean(tmp.phase$A[overlap.sites$rep1_idx[
            overlap.sites$rep2_idx==j]],na.rm=TRUE)
          tmp.seg$B[overlap.sites$rep2_idx[
            overlap.sites$rep2_idx==j]]<-mean(tmp.phase$B[overlap.sites$rep1_idx[
              overlap.sites$rep2_idx==j]], na.rm=TRUE)
        }
        tmp.seg$sample_id<-filenames
        
        collected.segs<-rbind(collected.segs,tmp.seg)
      }
    }
  }
  
  
  dir.create(glue("{cohort}/AS_CN_analyze/"))
  write.table(collected.segs,glue(
    "AS_CN_analyze/CN_annotated_segfiles.txt"),
    sep='\t',quote=F,row.names=F)
}
