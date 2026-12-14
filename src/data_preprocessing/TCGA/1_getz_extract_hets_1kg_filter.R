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
              default='TCGA-E2-A15H-01A.tsv'),
  make_option(c("-i", "--indir"), type="character", 
              help="input directory",
              default='BRCA'),
  make_option(c("-o", "--outdir"), type="character", 
              help="output directory",default='refilter'))))


## look at the original callstats file
pat.id<-gsub("\\.tsv","",option_list$callstat)
print(pat.id)
original.cs<-fread(
  paste0("/czdata/mleventh/TCGA_phase/",option_list$indir,
         "/callstats/",option_list$callstat))

## this file is a downloaded version of gs://gcp-public-data--broad-references/hg38/v0/1000G_phase1.snps.high_confidence.hg38.vcf.gz*
## filtered to chromsomes 1-22,X and Y. This code will assume this filtering has already been done
## and moved to the references folder
interval.list<-fread("references/1000G_phase1.snps.high_confidence_1_22_XY.hg38.interval_list",
                     skip=25)
colnames(interval.list)[1:3]<-c("chr","start","end")

original.cs$mapq_ratio <- original.cs[[
  "map_Q0_reads"]]/original.cs[["total_reads"]]

tumor_total_reads <- original.cs[["total_reads"]] - rowSums(
  original.cs[,c("n_ref_count", "n_alt_count"),
              with=FALSE])
frac_prefiltered = 1 - rowSums(original.cs[,c("t_ref_count",
                                              "t_alt_count"),
                                           with=FALSE])/tumor_total_reads
max_frac_prefiltered<-0.1
prefilter_pass_idx = frac_prefiltered <= max_frac_prefiltered

## make sure germline callstats variants are actually heterozygous
original.cs$betapod = abs(log(1-pbeta(0.5, 
                                      original.cs$n_alt_count + 1, 
                                      original.cs$n_ref_count  + 1)
) - log(pbeta(
  0.5,
  original.cs$n_alt_count + 1, 
  original.cs$n_ref_count + 1)))


## insist on a minimum SNP coverage and maximum mapq ratio
original.cs.filtered<-original.cs[original.cs$mapq_ratio<=0.05&
                                    original.cs$betapod<2.5&
            (original.cs$n_alt_count+original.cs$n_ref_count)>=10&
                                    prefilter_pass_idx]

original.cs.filtered$chr<-original.cs.filtered$contig
original.cs.filtered$start<-original.cs.filtered$position
original.cs.filtered$end<-original.cs.filtered$position
original.cs.filtered$variantID<-paste0(original.cs.filtered$contig, ":",
                                       original.cs.filtered$position,":",
                                       original.cs.filtered$ref_allele,":",
                                       original.cs.filtered$alt_allele)

overlaps.kg<-determine_anchor_overlap(original.cs.filtered,
                                      interval.list)

original.cs.kg<-original.cs.filtered[overlaps.kg$rep1[!duplicated(overlaps.kg$rep1_idx)],
                                     c("contig","position","ref_allele","alt_allele",
                                       "variantID","t_ref_count","t_alt_count"),
                                     with=FALSE]

colnames(original.cs.kg)[c(3,4,6,7)]<-c("refAllele","altAllele","refCount",
                                        "altCount")


fwrite(original.cs.kg,
       paste0(option_list$indir,
              "/allelic_counts/",option_list$outdir,
              "/",pat.id,"_AllelicReadCounts_1kGP.tsv.gz"),
       sep='\t',quote=F,row.names=FALSE,compress="gzip")
