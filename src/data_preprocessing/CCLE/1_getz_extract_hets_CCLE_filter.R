library(data.table)
library(GenomicRanges)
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
    make_option(c("-c", "--callstat"), type="character", 
                help="input call stats file to filter",
                default='BT549.tsv'),
    make_option(c("-i", "--indir"), type="character", 
                help="input directory",
                default='CCLE_phase'),
    make_option(c("-o", "--outdir"), type="character", 
                help="output directory",default='refilter'))))


## look at the original callstats file
pat.id<-gsub("\\.tsv","",option_list$callstat)
print(pat.id)
original.cs<-fread(
  paste0("/czdata/mleventh/",option_list$indir,
         "/callstats/",option_list$callstat),
  skip="#CHROM")

in.meta<-fread("/czdata/mleventh/CCLE_terra_metadata/CCLE_coverage_metadata.tsv")
samp.id<-colnames(original.cs)[[ncol(original.cs)]]

## this file is a downloaded version of gs://gcp-public-data--broad-references/hg38/v0/1000G_phase1.snps.high_confidence.hg38.vcf.gz*
## filtered to chromsomes 1-22,X and Y. This code will assume this filtering has already been done
## and moved to the references folder
interval.list<-fread("references/1000G_phase1.snps.high_confidence_1_22_XY.hg38.interval_list",
                     skip=25)
colnames(interval.list)[1:3]<-c("chr","start","end")

# 10:116162:A:C
original.cs$chr<-original.cs$`#CHROM`
original.cs$start<-original.cs$POS
original.cs$end<-original.cs$POS
original.cs$contig<-original.cs$`#CHROM`
original.cs$position<-original.cs$POS

colnames(original.cs)[colnames(original.cs)%in%c("ID","REF","ALT")]<-c("variantID","ref_allele",
                                                                      "alt_allele")

## mutations did NOT come from mutect1 but mutect2, so we need to make sure we
## use the genotyping calls to extract heterozygous mutations
if(samp.id%in%colnames(original.cs)){
  original.cs$GT<-gsub(":.*$","",original.cs[[samp.id]])
  original.cs<-original.cs[original.cs$GT%in%c("0/1","1/0","1|0","0|1")]
  original.cs$t_ref_count<-as.numeric(sapply(strsplit(sapply(strsplit(
    original.cs[[samp.id]],":"),`[`,2),","),`[`,1))
  original.cs$t_alt_count<-as.numeric(sapply(strsplit(sapply(strsplit(
    original.cs[[samp.id]],":"),`[`,2),","),`[`,2))
}else{
  original.cs$GT<-gsub(":.*$","",original.cs[[pat.id]])
  original.cs<-original.cs[original.cs$GT%in%c("0/1","1/0","1|0","0|1")]
  original.cs$t_ref_count<-as.numeric(sapply(strsplit(sapply(strsplit(
    original.cs[[pat.id]],":"),`[`,2),","),`[`,1))
  original.cs$t_alt_count<-as.numeric(sapply(strsplit(sapply(strsplit(
    original.cs[[pat.id]],":"),`[`,2),","),`[`,2))
}

overlaps.kg<-determine_anchor_overlap(original.cs,
                                      interval.list)

original.cs.kg<-original.cs[overlaps.kg$rep1[!duplicated(overlaps.kg$rep1_idx)],
                                     c("contig","position","ref_allele","alt_allele",
                                       "variantID","t_ref_count","t_alt_count"),
                                     with=FALSE]

colnames(original.cs.kg)[c(3,4,6,7)]<-c("refAllele","altAllele","refCount",
                                        "altCount")


fwrite(original.cs.kg,
       paste0(option_list$indir,"allelic_counts/",option_list$outdir,
              "/",pat.id,"_AllelicReadCounts_1kGP.tsv.gz"),
       sep='\t',quote=F,row.names=FALSE,compress="gzip")
