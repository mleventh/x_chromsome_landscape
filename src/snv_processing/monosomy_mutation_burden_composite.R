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

# cohort.list<-c("ACC","BLCA","LGG","BRCA","CESC","CHOL","CRC","ESCA","GBM",
#                "HNSC","KICH","KIRC","KIRP","LIHC","LUAD","LUSC","DLBC","MESO",
#                "OV","PAAD","PCPG","SARC","SKCM","PRAD","TGCT",
#                "STAD","THYM","THCA","UCS","UCEC","UVM")

## just get per cohort chrom mutation burdenxxw
monosomies<-list()
burden.list<-list()
disomies<-list()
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

snv<-fread("/czdata/mleventh/TCGA_phase/somatic_mafs/final_freeze/combined_11_04_2026.PM.final.tsv.gz",
            select=c("Hugo_Symbol","Chromosome","Variant_Classification","Variant_Type","Tumor_Sample_Barcode",
                     "cohort_id",#"Is_microsatellite",
                     "Reference_Allele",
                     "Tumor_Seq_Allele2","ref_context","Start_position","End_position")
           )

#fa <- FaFile("/czdata/References/GRCh38/hg38.fa")

for(cohort in c(cohort)){
  print(cohort)
  
  snvs<-snv[#!snv$Is_microsatellite&
              snv$cohort_id%in%cohort]
  
  # snv$start<-snv$Start_position
  # snv$end<-snv$End_position
  # 
  # self.overlap<-determine_anchor_overlap(snv,snv)
  # 
  # ## check for nonoverlapping TNP,ONP
  # multilap<-self.overlap[self.overlap$rep1_idx!=self.overlap$rep2_idx,]
  # snv<-snv[(seq_len(nrow(snv))%in%multilap$rep1_idx&
  #                  snv$Variant_Type%in%c("TNP","ONP"))|
  #                      !seq_len(nrow(snv))%in%multilap$rep1_idx]
  # 
  # self.overlap<-determine_anchor_overlap(snv,snv)
  # 
  # ## check for nonoverlapping TNP
  # multilap<-self.overlap[self.overlap$rep1_idx!=self.overlap$rep2_idx,]
  # snv<-snv[(seq_len(nrow(snv))%in%multilap$rep1_idx&
  #                  snv$Variant_Type%in%c("ONP"))|
  #                      !seq_len(nrow(snv))%in%multilap$rep1_idx]
  
  if(cohort%in%c("UCEC","OV","UCS","CESC")){
    seg.assign<-fread(glue(
      "/czlab/mleventh/TCGA_phase/{cohort}/RNA_correct_phase/review/recover/CN_Xi_Xa_annotated_segments.txt"))
  }else{
    seg.assign<-fread(glue(
      "/czlab/mleventh/TCGA_phase/{cohort}/RNA_correct_phase/review/recover/CN_Xi_Xa_annotated_segments_withmale_phase.txt"))
  }
  
  seg.auto<-seg.assign[seg.assign$Chromosome%in%seq(1,22),]
  
  for(samp in unique(seg.auto$sample_id)){
    seg.sub<-seg.auto[seg.auto$sample_id%in%c(samp)]
    
    total.mono<-data.table()
    total.disomy<-data.table()
    
    snvs.x<-snvs[snvs$Chromosome%in%c("chrX"),]
    
    
    for(chr in unique(seg.sub$Chromosome)){
      tmp.dat<-seg.sub[seg.sub$Chromosome%in%c(chr)&
                         seg.sub$length>1e6]
      
      if(perc.true(round(tmp.dat$A_corr)==1&round(tmp.dat$B_corr)==0)|
         perc.true(round(tmp.dat$A_corr)==0&round(tmp.dat$B_corr)==1)){
        tmp.mono<-data.table(sample=samp,chromosome=chr)
        monosomies[[paste0(samp,"_",chr)]]<-tmp.mono
        
        snv.mono<-snvs[snvs$Chromosome%in%paste0("chr",tmp.mono$chromosome)&
                        snvs$Tumor_Sample_Barcode%in%tmp.mono$sample,]
        
        total.mono<-rbind(total.mono,snv.mono)
      }else if(perc.true(round(tmp.dat$A_corr)==1&round(tmp.dat$B_corr)==1)){
        tmp.mono<-data.table(sample=samp,chromosome=chr)
        disomies[[paste0(samp,"_",chr)]]<-tmp.mono
        
        snv.mono<-snvs[snvs$Chromosome%in%paste0("chr",tmp.mono$chromosome)&
                        snvs$Tumor_Sample_Barcode%in%tmp.mono$sample,]
        total.disomy<-rbind(total.disomy,snv.mono)
      }
    }
    
    if(nrow(total.mono)>0){ 
      monosomy.size<-sum(chr.sizes$right[gsub("p|q",
                                              "",chr.sizes$label)%in%
                                           unique(total.mono$Chromosome)&
                                           grepl("q",chr.sizes$label)])
      
      tmp.burden<-data.table(Tumor_Sample_Barcode=samp,
                             V1=nrow(total.mono)/(monosomy.size/1e6),
                             cohort=cohort,
                             group="autosomal monosomy")
      burden.list[[paste0(samp,"_",chr)]]<-tmp.burden
    }
    
    if(nrow(total.disomy)>0){
      
      monosomy.size<-sum(chr.sizes$right[gsub("p|q",
                                              "",chr.sizes$label)%in%
                                           unique(total.disomy$Chromosome)&
                                           grepl("q",chr.sizes$label)])
      
      tmp.burden<-data.table(Tumor_Sample_Barcode=samp,
                             V1=nrow(total.disomy)/(monosomy.size/1e6),
                             cohort=cohort,
                             group="autosomal disomy")
      disomy.burden.list[[paste0(samp,"_",chr)]]<-tmp.burden
    }
  }
}

snv.burden.x<-snvs[snvs$Chromosome%in%c("chrX")
  ,.N/x.size,by=c("Tumor_Sample_Barcode"#,"signature"
  )]
snv.burden.x$cohort<-cohort
snv.burden.x$group<-"X"

monosomy.dt<-do.call("rbind",monosomies)
burden.dt<-do.call("rbind",burden.list)

disomy.dt<-do.call("rbind",disomies)
disomy.burden.dt<-do.call("rbind",disomy.burden.list)

dir.create("/czlab/mleventh/TCGA_phase/snv_associations/burdens/recover/composite/final_freeze/")
write.table(monosomy.dt,
            paste0("/czlab/mleventh/TCGA_phase/snv_associations/burdens/recover/final_freeze/",
                   cohort,
                   "_monosomy_samples_chr_nonoverlap.txt"),
            sep='\t',quote=F,row.names=F)
write.table(burden.dt,
            paste0("/czlab/mleventh/TCGA_phase/snv_associations/burdens/recover/final_freeze/",
                   cohort,
                   "_monosomy_mutation_burden_nonoverlap.txt"),
            sep='\t',quote=F,row.names=F)

write.table(disomy.dt,
            paste0("/czlab/mleventh/TCGA_phase/snv_associations/burdens/recover/final_freeze/",
                   cohort,
                   "_disomy_samples_chr_nonoverlap.txt"),
            sep='\t',quote=F,row.names=F)
write.table(disomy.burden.dt,
            paste0("/czlab/mleventh/TCGA_phase/snv_associations/burdens/recover/final_freeze/",
                   cohort,
                   "_disomy_mutation_burden_nonoverlap.txt"),
            sep='\t',quote=F,row.names=F)

write.table(snv.burden.x,
            paste0("/czlab/mleventh/TCGA_phase/snv_associations/burdens/recover/final_freeze/",
                   cohort,
                   "_x_mutation_burden_nonoverlap.txt"),
            sep='\t',quote=F,row.names=F)

