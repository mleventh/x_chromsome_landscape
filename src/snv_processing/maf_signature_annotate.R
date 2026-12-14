library(data.table)
library(ggplot2)
library(glue)
library(optparse)
library(Biostrings)
library(Rsamtools)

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

context78<-c('AC>CA', 'AC>CG', 'AC>CT', 'AC>GA', 'AC>GG', 'AC>GT', 'AC>TA', 'AC>TG', 'AC>TT', 'AT>CA',
             'AT>CC', 'AT>CG', 'AT>GA', 'AT>GC', 'AT>TA', 'CC>AA', 'CC>AG', 'CC>AT', 'CC>GA', 'CC>GG',
             'CC>GT', 'CC>TA', 'CC>TG', 'CC>TT', 'CG>AT', 'CG>GC', 'CG>GT', 'CG>TA', 'CG>TC', 'CG>TT',
             'CT>AA', 'CT>AC', 'CT>AG', 'CT>GA', 'CT>GC', 'CT>GG', 'CT>TA', 'CT>TC', 'CT>TG', 'GC>AA',
             'GC>AG', 'GC>AT', 'GC>CA', 'GC>CG', 'GC>TA', 'TA>AT', 'TA>CG', 'TA>CT', 'TA>GC', 'TA>GG',
             'TA>GT', 'TC>AA', 'TC>AG', 'TC>AT', 'TC>CA', 'TC>CG', 'TC>CT', 'TC>GA', 'TC>GG', 'TC>GT',
             'TG>AA', 'TG>AC', 'TG>AT', 'TG>CA', 'TG>CC', 'TG>CT', 'TG>GA', 'TG>GC', 'TG>GT', 'TT>AA',
             'TT>AC', 'TT>AG', 'TT>CA', 'TT>CC', 'TT>CG', 'TT>GA', 'TT>GC', 'TT>GG')

context83<-c('Cdel1', 'Cdel2', 'Cdel3', 'Cdel4', 'Cdel5', 'Cdel6+',
             'Tdel1', 'Tdel2', 'Tdel3', 'Tdel4', 'Tdel5', 'Tdel6+',
             'Cins0', 'Cins1', 'Cins2', 'Cins3', 'Cins4', 'Cins5+',
             'Tins0', 'Tins1', 'Tins2', 'Tins3', 'Tins4', 'Tins5+',
             '2del1', '2del2', '2del3', '2del4', '2del5', '2del6+',
             '3del1', '3del2', '3del3', '3del4', '3del5', '3del6+',
             '4del1', '4del2', '4del3', '4del4', '4del5', '4del6+',
             '5+del1', '5+del2', '5+del3', '5+del4', '5+del5', '5+del6+',
             '2ins0', '2ins1', '2ins2', '2ins3', '2ins4', '2ins5+',
             '3ins0', '3ins1', '3ins2', '3ins3', '3ins4', '3ins5+',
             '4ins0', '4ins1', '4ins2', '4ins3', '4ins4', '4ins5+',
             '5+ins0', '5+ins1', '5+ins2', '5+ins3', '5+ins4', '5+ins5+',
             '2delm1', '3delm1', '3delm2', '4delm1', '4delm2', '4delm3',
             '5+delm1', '5+delm2', '5+delm3', '5+delm4', '5+delm5+')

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

snv<-fread("/czdata/mleventh/TCGA_phase/somatic_mafs/consensus/combined_freeze_01_30_2026.refined_PM.dedup.msindel_annotated.intersection.tsv",
           select=c("Hugo_Symbol","Chromosome","Variant_Classification","Variant_Type","Tumor_Sample_Barcode",
                    "cohort_id","Is_microsatellite","Reference_Allele",
                    "Tumor_Seq_Allele2","ref_context","Start_position","End_position"))

weight.dict<-fread(paste0(
  "TCGA_mutation_sigs/sig-pcawg-intersect-20260730/weight_dictionaries/",
  cohort,"_weight_dict.txt"))

fa <- FaFile("/czdata/References/GRCh38/hg38.fa")

snvs<-snv[!snv$Is_microsatellite&
            snv$cohort_id%in%cohort]

snvs$context<-""
pos.bool<-snvs$Reference_Allele%in%c("C","T")
neg.bool<-snvs$Reference_Allele%in%c("G","A")
snvs$context[pos.bool]<-paste0(substring(snvs$ref_context[pos.bool],9,10),
                               "[",snvs$Reference_Allele[pos.bool],">",
                               snvs$Tumor_Seq_Allele2[pos.bool],"]",
                               substring(snvs$ref_context[pos.bool],12,13))

neg.strings<-paste0(substring(snvs$ref_context[neg.bool],9,10),
                    snvs$Tumor_Seq_Allele2[neg.bool],
                    snvs$Reference_Allele[neg.bool],
                    substring(snvs$ref_context[neg.bool],12,13))

neg.rc<-sapply(neg.strings,function(x){as.character(
  reverseComplement(DNAString(x)))})
snvs$context[neg.bool]<-paste0(substring(neg.rc,1,2),
                               "[",substring(neg.rc,3,3),">",
                               substring(neg.rc,4,4),"]",substring(neg.rc,5,6))

dnp.bool<-snvs$Variant_Type%in%c("DNP")
snvs$context[dnp.bool]<-paste0(snvs$Reference_Allele[dnp.bool],">",
                               snvs$Tumor_Seq_Allele2[dnp.bool])

snvs$context[dnp.bool&!snvs$context%in%context78]<-paste0(
  sapply(snvs$Reference_Allele[dnp.bool&!snvs$context%in%context78],function(x){as.character(
    reverseComplement(DNAString(x)))}),">",
  sapply(snvs$Tumor_Seq_Allele2[dnp.bool&!snvs$context%in%context78],function(x){as.character(
    reverseComplement(DNAString(x)))}))

## deletion context
del.idx<-which(snvs$Tumor_Seq_Allele2=="-")
dels<-snvs[snvs$Tumor_Seq_Allele2=="-",]
del.lens = sapply(dels$Reference_Allele,nchar)

contig.context<-c()
for(i in 1:nrow(dels)){
  
  tmp.del<-dels[i]
  pos1 <- GRanges(
    seqnames = c(tmp.del$Chromosome),
    ranges = IRanges(start = tmp.del$Start_position+as.numeric(del.lens[i]),
                     end = tmp.del$Start_position+as.numeric(del.lens[i])*6)
  )
  
  extracted_sequences1 <- getSeq(fa, pos1)
  extracted_sequences1 <- extracted_sequences1[[names(extracted_sequences1)]]
  
  context.list<-c()
  for(n in seq(1,5*del.lens[i],by=del.lens[i])){
    context.list <- c(context.list,as.character(extracted_sequences1[n: (n + del.lens[i]-1)]))
  }
  n_repeats <- 1
  for(c in context.list){
    if(c == tmp.del$Reference_Allele){
      n_repeats <- n_repeats+1
    }else{
      break
    }
  }
  microhomology <- 0
  if(n_repeats == 1){
    for(j in 1:nchar(tmp.del$Reference_Allele)){
      b1<-unlist(strsplit(tmp.del$Reference_Allele,""))[j]
      b2<-unlist(strsplit(context.list[1],""))[j]
      
      if(b1 == b2){
        microhomology <- microhomology+1
      }else{
        break
      }
    }
    prev.context <- GRanges(
      seqnames = c(tmp.del$Chromosome),
      ranges = IRanges(start = tmp.del$Start_position-as.numeric(del.lens[i]),
                       end = tmp.del$Start_position-1)
    )
    
    prev_context <- getSeq(fa, prev.context)
    prev_context <- as.character(prev_context[[names(prev_context)]])
    
    for(j in 1:nchar(tmp.del$Reference_Allele)){
      
      ref.rev<-stringi::stri_reverse(tmp.del$Reference_Allele)
      prev.rev<-stringi::stri_reverse(prev_context)
      b1<-unlist(strsplit(ref.rev,""))[j]
      b2<-unlist(strsplit(prev.rev,""))[j]
      
      if (b1 == b2){
        microhomology <- microhomology+1
      }else{
        break
      }
    }
  }
  if(del.lens[i] == 1){
    pre <- ifelse(tmp.del$Reference_Allele%in%c('C','G'),'C','T')
  }else if(del.lens[i] >= 5){
    pre <- '5+'
  }else{
    pre<-del.lens[i]
  }
  if(microhomology >= 5){
    post <- 'm5+'
  }else if(microhomology){
    post <- paste0('m',microhomology)
  }else if(n_repeats == 6){
    post <- '6+'
  }else{
    post <- n_repeats
  }
  contig.context<-c(contig.context,paste0(pre,'del',post))
}

snvs$context[del.idx]<-contig.context

## insertion context
del.idx<-which(snvs$Reference_Allele=="-")
dels<-snvs[snvs$Reference_Allele=="-",]
del.lens = sapply(dels$Tumor_Seq_Allele2,nchar)

contig.context<-c()
for(i in 1:nrow(dels)){
  
  tmp.del<-dels[i]
  pos1 <- GRanges(
    seqnames = c(tmp.del$Chromosome),
    ranges = IRanges(start = tmp.del$Start_position+1,
                     end = tmp.del$Start_position+1+as.numeric(del.lens[i])*5)
  )
  
  extracted_sequences1 <- getSeq(fa, pos1)
  extracted_sequences1 <- extracted_sequences1[[names(extracted_sequences1)]]
  
  context.list<-c()
  for(n in seq(1,5*del.lens[i],by=del.lens[i])){
    context.list <- c(context.list,as.character(extracted_sequences1[n: (n + del.lens[i]-1)]))
  }
  n_repeats <- 0
  for(c in context.list){
    if(c == tmp.del$Tumor_Seq_Allele2){
      n_repeats <- n_repeats+1
    }else{
      break
    }
  }
  
  if(del.lens[i] == 1){
    pre <- ifelse(tmp.del$Tumor_Seq_Allele2%in%c('C','G'),'C','T')
  }else if(del.lens[i] >= 5){
    pre <- '5+'
  }else{
    pre<-del.lens[i]
  }
  if(n_repeats == 5){
    post <- '5+'
  }else{
    post <- n_repeats
  }
  contig.context<-c(contig.context,paste0(pre,'ins',post))
}

snvs$context[del.idx]<-contig.context

# snvs.merge<-merge(snvs,weight.dict,by.x=c("Tumor_Sample_Barcode","context"),
#                   by.y=c("sample_id","context"))

fwrite(snvs,paste0("TCGA_mutation_sigs/sig-pcawg-intersect-20260730/",
                         cohort,"_annotated_maf.txt"),
       sep='\t',quote=F,row.names=F)