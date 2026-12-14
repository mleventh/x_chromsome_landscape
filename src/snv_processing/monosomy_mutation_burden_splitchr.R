library(data.table)
library(ggplot2)
library(glue)
library(optparse)
# library(Biostrings)
# library(Rsamtools)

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

chr.sizes<-fread("/czdata/References/GRCh38/ChrArms.txt")

chr.lens<-chr.sizes[grepl("q",chr.sizes$label),]
chr.lens$chr<-gsub("q","",chr.lens$label)

exon.lens<-fread("/czdata/mleventh/ref/exon_intervals_grch38.txt")

# cohort.list<-c("ACC","BLCA","LGG","BRCA","CESC","CHOL","CRC","ESCA","GBM",
#                "HNSC","KICH","KIRC","KIRP","LIHC","LUAD","LUSC","DLBC","MESO",
#                "OV","PAAD","PCPG","SARC","SKCM","PRAD","TGCT",
#                "STAD","THYM","THCA","UCS","UCEC","UVM")

## just get per cohort chrom mutation burdenxxw
burden.list<-list()
disomy.burden.list<-list()
x.burden.list<-list()

x.size<-156040895/1e6

option_list <- parse_args(OptionParser(
  usage = "%prog [options] callstat indir outdir",
  description="filter callstat file to hets",option_list=list(
    make_option(c("-v", "--verbose"), action="store_true", default=TRUE,
                help="Print extra output [default]"),
    make_option(c("-q", "--quietly"), action="store_false",
                dest="verbose", help="Print little output"),
    make_option(c("-c", "--cohort"), type="character", 
                help="cohort",
                default='TGCT'),
    make_option(c("-m", "--mode"), action = "store_true",default = FALSE,
                help="mode"))))

cohort<-option_list$cohort
signature<-option_list$mode

# snv<-fread("/czdata/mleventh/TCGA_phase/somatic_mafs/consensus/combined_freeze_01_30_2026.refined_PM.dedup.msindel_annotated.intersection.tsv",
#            select=c("Hugo_Symbol","Chromosome","Variant_Classification","Variant_Type","Tumor_Sample_Barcode",
#                     "cohort_id","Is_microsatellite","Reference_Allele",
#                     "Tumor_Seq_Allele2","ref_context","Start_position","End_position"))

#gencode$chr<-gsub("chr","",gencode$chr)

snv<-fread("/czdata/mleventh/TCGA_phase/somatic_mafs/final_freeze/combined_11_04_2026.PM.final.tsv.gz",
           select=c("Hugo_Symbol","Chromosome","Variant_Classification","Variant_Type","Tumor_Sample_Barcode",
                    "cohort_id",#"Is_microsatellite",
                    "Reference_Allele",
                    "Tumor_Seq_Allele2","ref_context","Start_position","End_position"))

# snv<-fread(cmd="gzip -dc /czdata/mleventh/TCGA_phase/somatic_mafs/final_freeze/combined_11_04_2026.PM.final.tsv.gz | head -n 100001",
#            select=c("Hugo_Symbol","Chromosome","Variant_Classification","Variant_Type","Tumor_Sample_Barcode",
#                     "cohort_id",#"Is_microsatellite",
#                     "Reference_Allele",
#                     "Tumor_Seq_Allele2","ref_context","Start_position","End_position"))

#fa <- FaFile("/czdata/References/GRCh38/hg38.fa")

exon.lens<-fread("/czdata/mleventh/ref/exon_sizes_grch38.txt")

for(cohort in c(cohort)){
  print(cohort)
  
  # snv<-fread(paste0("TCGA_mutation_sigs/sig-pcawg-intersect-20260730/",
  #        cohort,"_annotated_maf.txt"))
  
  monosomies<-fread(paste0("/czlab/mleventh/TCGA_phase/snv_associations/burdens/recover/final_freeze/",
                           cohort,
                           "_monosomy_samples_chr_nonoverlap.txt"))
  monosomies$dict<-paste0(monosomies$sample,";",monosomies$chromosome)
  
  disomies<-fread(paste0("/czlab/mleventh/TCGA_phase/snv_associations/burdens/recover/final_freeze/",
                           cohort,
                           "_disomy_samples_chr_nonoverlap.txt"))
  disomies$dict<-paste0(disomies$sample,";",disomies$chromosome)
  
  if(signature){
    snvs<-snv[#!snv$Is_microsatellite&
                snv$cohort_id%in%cohort&
                snv$Variant_Classification%in%c("Frame_Shift_Del","Missense_Mutation",
                                                "Splice_Site","DE_NOVO_START_OUT_FRAME",
                                                "Nonstop_Mutation","Nonsense_Mutation",
                                                "START_CODON_SNP","Frame_Shift_Ins",
                                                "START_CODON_INS")]
    chr.lens<-exon.lens
    
    x.size<-chr.lens$right[chr.lens$chr%in%c("chrX")]
  }else{
    snvs<-snv[#!snv$Is_microsatellite&
                snv$cohort_id%in%cohort] 
  }
  
  snvs$dict<-paste0(snvs$Tumor_Sample_Barcode,";",gsub("chr","",snvs$Chromosome))
  
  snvs.size<-merge(snvs,chr.lens[,c("chr","right")],by.x=c("Chromosome"),
                   by.y=c("chr"))
  snvs.mono<-snvs.size[snvs.size$dict%in%monosomies$dict,]
  snvs.diso<-snvs.size[snvs.size$dict%in%disomies$dict,]

  snvs.mono.burd<-snvs.mono[,.N/(right/1e6),by=c("Tumor_Sample_Barcode",
                                                 "Chromosome",
                                                 "cohort_id")]
  burden.dt<-snvs.mono.burd[!duplicated(snvs.mono.burd),]
  burden.dt$group<-"autosomal monosomy"
  
  snvs.diso.burd<-snvs.diso[,.N/(right/1e6),by=c("Tumor_Sample_Barcode",
                                                 "Chromosome",
                                                 "cohort_id")]
  disomy.dt<-snvs.diso.burd[!duplicated(snvs.diso.burd),]
  disomy.dt$group<-"autosomal disomy"
  
  if(signature){
    write.table(burden.dt,
                paste0("/czlab/mleventh/TCGA_phase/snv_associations/burdens/recover/composite/separate_chr/coding/final_freeze/",
                       cohort,
                       "_monosomy_mutation_burden_nonoverlap.txt"),
                sep='\t',quote=F,row.names=F)
    
    write.table(disomy.dt,
                paste0("/czlab/mleventh/TCGA_phase/snv_associations/burdens/recover/composite/separate_chr/coding/final_freeze/",
                       cohort,
                       "_disomy_mutation_burden_nonoverlap.txt"),
                sep='\t',quote=F,row.names=F)
  }else{
    dir.create("/czlab/mleventh/TCGA_phase/snv_associations/burdens/recover/composite/separate_chr/final_freeze/")
    write.table(burden.dt,
                paste0("/czlab/mleventh/TCGA_phase/snv_associations/burdens/recover/composite/separate_chr/coding/final_freeze/",
                       cohort,
                       "_monosomy_mutation_burden_nonoverlap.txt"),
                sep='\t',quote=F,row.names=F)
    
    write.table(disomy.dt,
                paste0("/czlab/mleventh/TCGA_phase/snv_associations/burdens/recover/composite/separate_chr/coding/final_freeze/",
                       cohort,
                       "_disomy_mutation_burden_nonoverlap.txt"),
                sep='\t',quote=F,row.names=F)
  }
  
  ## full burdens
  burd.count<-snvs.mono[,.N,by=c("Tumor_Sample_Barcode",
                                                 "cohort_id")]
  monosomy.size<-snvs.mono[!duplicated(snvs.mono[,c("Chromosome",
                                                    "Tumor_Sample_Barcode")]),
                           sum(right)/1e6,by=c("Tumor_Sample_Barcode")]
  
  burden.dt<-merge(burd.count,monosomy.size,by=c("Tumor_Sample_Barcode"))
  burden.dt$V1<-burden.dt$N/burden.dt$V1
  burden.dt<-burden.dt[!duplicated(burden.dt),c("Tumor_Sample_Barcode",
                                                          "cohort_id","V1")]
  burden.dt$group<-"autosomal monosomy"
  
  burd.count<-snvs.diso[,.N,by=c("Tumor_Sample_Barcode",
                                 "cohort_id")]
  disomy.size<-snvs.diso[!duplicated(snvs.diso[,c("Chromosome",
                                                    "Tumor_Sample_Barcode")]),
                           sum(right)/1e6,by=c("Tumor_Sample_Barcode")]
  
  disomy.dt<-merge(burd.count,disomy.size,by=c("Tumor_Sample_Barcode"))
  disomy.dt$V1<-disomy.dt$N/disomy.dt$V1
  disomy.dt<-disomy.dt[!duplicated(disomy.dt),c("Tumor_Sample_Barcode",
                                                          "cohort_id","V1")]
  disomy.dt$group<-"autosomal disomy"
  
  x.dt<-snvs[snvs$Chromosome%in%c("chrX"),]
  x.burden<-x.dt[,.N/(x.size/1e6),by=c("Tumor_Sample_Barcode",
                                       "cohort_id")]
  x.burden$group<-"X"
  
  if(signature){
    dir.create("/czlab/mleventh/TCGA_phase/snv_associations/burdens/recover/composite/coding/final_freeze")
    write.table(disomy.dt,paste0("/czlab/mleventh/TCGA_phase/snv_associations/burdens/recover/composite/coding/final_freeze/",
                             cohort,"_disomy_mutation_burden_nonoverlap.txt"),
                            sep='\t',quote=F,row.names=F)
    write.table(x.burden,paste0("/czlab/mleventh/TCGA_phase/snv_associations/burdens/recover/composite/coding/final_freeze/",
                        cohort,"_x_mutation_burden_nonoverlap.txt"),
                       sep='\t',quote=F,row.names=F)
    write.table(burden.dt,paste0("/czlab/mleventh/TCGA_phase/snv_associations/burdens/recover/composite/coding/final_freeze/",
                               cohort,"_monosomy_mutation_burden_nonoverlap.txt"),
                              sep='\t',quote=F,row.names=F)
  }else{
    dir.create("/czlab/mleventh/TCGA_phase/snv_associations/burdens/recover/composite/coding/final_freeze")
    write.table(disomy.dt,paste0("/czlab/mleventh/TCGA_phase/snv_associations/burdens/recover/composite/final_freeze/",
                                 cohort,"_disomy_mutation_burden_nonoverlap.txt"),
                sep='\t',quote=F,row.names=F)
    write.table(x.burden,paste0("/czlab/mleventh/TCGA_phase/snv_associations/burdens/recover/composite/final_freeze/",
                                cohort,"_x_mutation_burden_nonoverlap.txt"),
                sep='\t',quote=F,row.names=F)
    write.table(burden.dt,paste0("/czlab/mleventh/TCGA_phase/snv_associations/burdens/recover/composite/final_freeze/",
                                 cohort,"_monosomy_mutation_burden_nonoverlap.txt"),
                sep='\t',quote=F,row.names=F)
  }
}

