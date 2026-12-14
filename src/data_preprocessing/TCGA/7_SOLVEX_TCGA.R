library(data.table)
library(ggplot2)
library(stringr)
library(GenomicRanges)
library(glue)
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
    make_option(c("-c", "--cohort"), type="character", 
                help="cohort",
                default='BRCA'))))

cohort<-option_list$cohort

#compiled segmentation files
segcompile<-fread(glue(
  "{cohort}/CN_annotated_segfiles.txt"))


## subset analysis to just the tumors that do not have obvious, whole chromosome losses of heterozygosity
seg.x<-segcompile[segcompile$Chromosome%in%c("X")&
                    segcompile$length>=1e6,]
seg.x$roundA<-round(seg.x$A_corr)
seg.x$roundB<-round(seg.x$B_corr)

unique.round.count.a<-seg.x[,uniqueN(roundA),by="sample_id"]
unique.vals.a<-seg.x[,unique(roundA),by="sample_id"]

unique.round.count.b<-seg.x[,uniqueN(roundB),by="sample_id"]
unique.vals.b<-seg.x[,unique(roundB),by="sample_id"]

flat.examples<-unique(seg.x$sample_id[seg.x$sample_id%in%
                                     unique.round.count.a$sample_id[
                                       unique.round.count.a$V1==1
                                     ]&seg.x$sample_id%in%
                                     unique.round.count.b$sample_id[
                                       unique.round.count.b$V1==1
                                     ]])

flat.examples.rev<-flat.examples

## 0:1 ratios
zeros.a<-unique.vals.a$sample_id[unique.vals.a$V1==0]
zeros.b<-unique.vals.b$sample_id[unique.vals.b$V1==0]

ones.a<-unique.vals.a$sample_id[unique.vals.a$V1==1]
ones.b<-unique.vals.b$sample_id[unique.vals.b$V1==1]

twos.a<-unique.vals.a$sample_id[unique.vals.a$V1==2]
twos.b<-unique.vals.b$sample_id[unique.vals.b$V1==2]

threes.a<-unique.vals.a$sample_id[unique.vals.a$V1==3]
threes.b<-unique.vals.b$sample_id[unique.vals.b$V1==3]

fours.a<-unique.vals.a$sample_id[unique.vals.a$V1==4]
fours.b<-unique.vals.b$sample_id[unique.vals.b$V1==4]

zero.one<-unique(seg.x$sample_id[seg.x$sample_id%in%flat.examples.rev&
                                ((seg.x$sample_id%in%zeros.a&
                                    seg.x$sample_id%in%ones.b)|
                                   (seg.x$sample_id%in%zeros.b&
                                      seg.x$sample_id%in%ones.a))])

x.del.table<-data.table(sample_id=zero.one,group="Xi del",
                        tumor=glue("{cohort}"))

dir.create(glue(
  "{cohort}/CN_summary_dat/"))
write.table(x.del.table,glue(
  "{cohort}/CN_summary_dat/Xi_{cohort}_del_samples.txt"),
  sep='\t',row.names=FALSE,quote=F)

none.cols<-unique(seg.x$sample_id[seg.x$sample_id%in%flat.examples.rev&
                                 ((seg.x$sample_id%in%ones.a&
                                     seg.x$sample_id%in%ones.b))])

none.samples<-data.table(sample_id=none.cols,group="No change",
                         tumor=glue("{cohort}"))

write.table(none.samples,glue(
  "{cohort}/CN_summary_dat/flat_{cohort}_samples.txt"),
  sep='\t',row.names=FALSE,quote=F)

## 2:2 samples
two.cols<-unique(seg.x$sample_id[seg.x$sample_id%in%flat.examples.rev&
                                ((seg.x$sample_id%in%twos.a&
                                    seg.x$sample_id%in%twos.b))])

two.samples<-data.table(sample_id=two.cols,group="No change",
                        tumor=glue("{cohort}"))

write.table(two.samples,glue(
  "{cohort}/CN_summary_dat/{cohort}_two_two_samples.txt"),
  sep='\t',row.names=FALSE,quote=F)

# 1:2 samples
one.two.cols<-unique(seg.x$sample_id[seg.x$sample_id%in%flat.examples.rev&
                                    ((seg.x$sample_id%in%twos.a&
                                        seg.x$sample_id%in%ones.b)|
                                       (seg.x$sample_id%in%twos.b&
                                          seg.x$sample_id%in%ones.a))])

one.two.samples<-data.table(sample_id=one.two.cols,group="1:2 ratio of X",
                            tumor=glue("{cohort}"))

write.table(one.two.samples,glue(
  "{cohort}/CN_summary_dat/{cohort}_one_two_samples.txt"),
  sep='\t',row.names=FALSE,quote=F)

## 1:3 ratios
one.three.cols<-unique(seg.x$sample_id[seg.x$sample_id%in%flat.examples.rev&
                                      ((seg.x$sample_id%in%threes.a&
                                          seg.x$sample_id%in%ones.b)|
                                         (seg.x$sample_id%in%threes.b&
                                            seg.x$sample_id%in%ones.a))])

one.three.cols.table<-data.table(sample_id=one.three.cols,group="1:3 ratio of X",
                                 tumor=glue("{cohort}"))

write.table(one.three.cols.table,glue(
  "{cohort}/CN_summary_dat/{cohort}_one_three_samples.txt"),
  sep='\t',row.names=FALSE,quote=F)

zero.two<-unique(seg.x$sample_id[seg.x$sample_id%in%flat.examples.rev&
                                ((seg.x$sample_id%in%zeros.a&
                                    seg.x$sample_id%in%twos.b)|
                                   (seg.x$sample_id%in%zeros.b&
                                      seg.x$sample_id%in%twos.a))])

zero.two.table<-data.table(sample_id=zero.two,group="Xi del",
                           tumor=glue("{cohort}"))

write.table(zero.two.table,glue(
  "{cohort}/CN_summary_dat/{cohort}_zero_two_samples.txt"),
  sep='\t',row.names=FALSE,quote=F)

xi.01.brca<-fread(glue(
  "{cohort}/CN_summary_dat/Xi_{cohort}_del_samples.txt"))
xi.12.brca<-fread(glue(
  "{cohort}/CN_summary_dat/{cohort}_one_two_samples.txt"))
xi.11.brca<-fread(glue(
  "{cohort}/CN_summary_dat/flat_{cohort}_samples.txt"))
xi.22.brca<-fread(glue(
  "{cohort}/CN_summary_dat/{cohort}_two_two_samples.txt"))
xi.02.brca<-fread(glue(
  "{cohort}/CN_summary_dat/{cohort}_zero_two_samples.txt"))


## terra metadata for cohort
ov.pur.ploid<-fread(glue("{cohort}.tsv"))

if(c("abs2_manual_review_ploidy")%in%colnames(ov.pur.ploid)){
  ov.pur.ploid$abs2_ploidy_WGS<-as.numeric(ov.pur.ploid$abs2_manual_review_ploidy)
  ov.pur.ploid$abs2_purity_WGS<-as.numeric(ov.pur.ploid$abs2_manual_review_purity)
}

ov.pur.ploid<-ov.pur.ploid[!is.na(ov.pur.ploid$abs2_purity_WGS)&
                             !is.na(ov.pur.ploid$abs2_ploidy_WGS)]


participant<-fread(glue("{cohort}_participant.tsv"))
direc.phase<-paste0(cohort,"/AD_corrected_read_counts/")
                      
# get the X chromsome phase from eagle
phase_file<-glue(
    '{cohort}_X.vcf.gz')
  
# get ASE results
direc.rna<-glue("{cohort}/ASE/")
file.prna<-dir(direc.rna,pattern="chrX")

file.phase<-dir(direc.phase)

#filenames<-gsub("_RNA_VAF_at_DNA_locus_chrX.txt","",file.prna)
filenames<-gsub(".RNA.chrX.hetSNP.AD.txt","",file.prna)
filenames.phase<-gsub("_AD_corrected_read_counts.txt","",file.phase)

file.phase.match<-file.phase[match(filenames,filenames.phase)]

cn.segs<-fread(glue(
  "{cohort}/AS_CN_analyze/CN_annotated_segfiles.txt"))

## downloaded from UCSC genome browser
gencode<-fread("data/gencode.v25.annotation.gtf")

colnames(gencode)[c(1,4,5)]<-c("chr","start","end")
gencode$gene_name<-gsub(
  'gene_name \\\"|\\"',"",
  str_extract(gencode$V9,
              'gene_name \\"[0-9A-Za-z-\\.]+'))
#gencode$chr<-gsub("chr","",gencode$chr)

gencode.exon<-gencode[gencode$V3%in%c("exon")&
                        gencode$chr%in%c("chrX"),]


ratio.files<-filenames[
    filenames%in%ov.pur.ploid$tumor_submitter_id]
}

## downloaded from UCSC genome broswer
cytobands<-fread("data/gBands.hg38.head.txt")
cytobands.sub<-cytobands[cytobands$chr%in%c("chrX")]
cytobands.sub$start_mb<-cytobands.sub$start/1e6
cytobands.sub$end_mb<-cytobands.sub$end/1e6

xist.locus<-gencode[gencode$gene_name%in%c("XIST")&
                      gencode$V3%in%c("gene")&
                      gencode$V2%in%c("HAVANA")]

tmp.assign<-data.table()

#i=30 for TCGA-13-0885-01A
#i=112 for TCGA-24-1842-01A
print(length(ratio.files))
for(i in 1:length(ratio.files)){
  print(ratio.files[i])
  
  if(file.exists(paste0(direc.rna,ratio.files[i],
                        ".RNA.chrX.hetSNP.AD.txt"))){
    sub.file<-fread(paste0(direc.rna,ratio.files[i],
                           ".RNA.chrX.hetSNP.AD.txt"))
  }else{
    next
  }
  
  if(file.exists(paste0(direc.phase,ratio.files[i],
                        "_AD_corrected_read_counts.txt"))){
    phased.dat<-fread(paste0(direc.phase,ratio.files[i],
                             "_AD_corrected_read_counts.txt"))
  }else{
    next
  }
  
  namelist<-c('#CHROM','POS','ID','REF','ALT','QUAL',
              'FILTER','INFO','FORMAT',ratio.files[i])
  
  header<-fread(phase_file,skip=33,select =namelist,nrows=0)
  
  if(ratio.files[i]%in%colnames(header)){
    phase<-fread(phase_file,skip=33,select =namelist)
  }else if(!ratio.files[i]%in%colnames(header)&
           file.exists(glue(
             '{cohort}_X.vcf.gz'))){
    phase<-fread(glue(
      '{cohort}_X.vcf.gz'),
      skip=33,select=namelist)
    
    if(!ratio.files[i]%in%colnames(phase)){
      next
    }
  }else{
    next
  }
  
  ## test if allelic counts file exists, otherwise skip
  if(file.exists(paste0(cohort,
                  "/allelic_counts/",
                  ratio.files[i],"_AllelicReadCounts_1kGP.tsv.gz"))){
    allelic.counts<-fread(
      paste0(cohort,
                  "/allelic_counts/",
                  ratio.files[i],"_AllelicReadCounts_1kGP.tsv.gz"))
  }else{
    next
  }
  allelic.x<-allelic.counts[allelic.counts$contig%in%c("chrX"),]
  allelic.x$totalCount_DNA<-allelic.x$refCount+allelic.x$altCount
  
  phase.het<-phase[phase[[ratio.files[i]]]%in%c("1|0","0|1"),]
  
  sub.file.merge.dna<-merge(sub.file,
                            allelic.x[,c("contig","position",
                                         "refAllele","altAllele",
                                         "totalCount_DNA")],
                            by=c("contig","position",
                                 "refAllele","altAllele"))
  
  merge.allele.counts<-merge(sub.file.merge.dna,
                             phase.het[,
                                       c('#CHROM','POS','REF','ALT',
                                         ratio.files[i]),
                                       with=FALSE],
                             by.x=c('contig','position','refAllele',
                                    'altAllele'),
                             by.y=c('#CHROM',"POS","REF","ALT"))
  
  merge.allele.counts$allelic_fraction<-merge.allele.counts$altCount/merge.allele.counts$totalCount
  merge.allele.counts$allelic_fraction[
    merge.allele.counts[[ratio.files[i]]]%in%c("0|1")]<-merge.allele.counts$refCount[
      merge.allele.counts[[ratio.files[i]]]%in%c("0|1")]/merge.allele.counts$totalCount[
        merge.allele.counts[[ratio.files[i]]]%in%c("0|1")]
  
  merge.allele.counts$start<-merge.allele.counts$position
  merge.allele.counts$end<-merge.allele.counts$position
  merge.allele.counts$chr<-merge.allele.counts$contig
  
  colnames(phased.dat)[1:3]<-c("chr","start","end")
  
  phased.dat.x<-phased.dat[phased.dat$chr%in%c("chrX"),]
  overlaps.phase<-determine_anchor_overlap(merge.allele.counts,phased.dat.x)
  
  merge.allele.counts$haplotype<-1
  merge.allele.counts$haplotype[
    overlaps.phase$rep1_idx]<-phased.dat.x$haplotype[overlaps.phase$rep2_idx]
  
  merge.allele.counts$RNA_AF<-merge.allele.counts$allelic_fraction
  merge.allele.counts$RNA_AF[
    merge.allele.counts$haplotype==(-1)]<-1-merge.allele.counts$RNA_AF[
      merge.allele.counts$haplotype==(-1)]
  
  merge.allele.counts$A<-merge.allele.counts$RNA_AF
  merge.allele.counts$B<-1-merge.allele.counts$RNA_AF
  
  sub.file.filt<-merge.allele.counts[merge.allele.counts$totalCount>=10&
                                       merge.allele.counts$totalCount_DNA>=10
  ]
  
  sub.exon<-determine_anchor_overlap(sub.file.filt,
                                     gencode.exon)
  
  sub.file.exon<-sub.file.filt[unique(sub.exon$rep1_idx),]
  
  ### find and correct putative flips after first 20 megabases
  imbalance<-sub.file.exon[sub.file.exon$position>2781479&
                             sub.file.exon$position<155701383&
                             (sub.file.exon$position<xist.locus$start|
                                sub.file.exon$position>xist.locus$end)
  ]
  
  if(nrow(imbalance)==0){
    next
  }
  
  imbalance$chr<-imbalance$contig
  imbalance$start<-imbalance$position
  imbalance$end<-imbalance$position
  
  ## search in range of existing switch sites to verify that the RNA
  ## is the same in the neighborhoods
  
  if(length(which(cn.segs$sample_id%in%ratio.files[i]&
                  cn.segs$Chromosome%in%c("X")))>0){
  cn.seg.sample<-cn.segs[cn.segs$sample_id%in%ratio.files[i]&
                           cn.segs$Chromosome%in%c("X")]
  }else{
    next
  }
  cn.seg.x<-cn.segs[cn.segs$sample_id%in%ratio.files[i]&
                      cn.segs$Chromosome%in%c("X")]
  cn.seg.sample$Chromosome<-paste0("chr",cn.seg.sample$Chromosome)
  
  seg.overlap<-determine_anchor_overlap(cn.seg.sample,phased.dat.x)
  phased.dat.x$segment<-1
  phased.dat.x$segment[
    seg.overlap$rep2_idx]<-seg.overlap$rep1_idx
  
  phased.dat.x[
    phased.dat.x$imbalance_likelihood>(-15)&!is.na(
      phased.dat.x$imbalance_likelihood),"n_balance":=.N,
    by="segment"]
  phased.dat.x[!is.na(
    phased.dat.x$imbalance_likelihood),"n_bin_segment":=.N,
    by="segment"]
  phased.dat.x$balance_percent<-phased.dat.x$n_balance/phased.dat.x$n_bin_segment
  
  balanced.seg<-cn.seg.sample[unique(phased.dat.x$segment[
    phased.dat.x$balance_percent>0.9]),]
  balanced.seg$segment<-unique(phased.dat.x$segment[
    phased.dat.x$balance_percent>0.9])
  balanced.seg<-balanced.seg[!is.na(balanced.seg$sample_id)]
  
  imbalance.rna.seg<-determine_anchor_overlap(imbalance,
                                              balanced.seg)
  
  imbalanced.segment.overlap<-determine_anchor_overlap(imbalance,
                                                       cn.seg.sample)
  
  balanced.idx<-unique(balanced.seg$segment[
    which(!balanced.seg$segment%in%c(1,nrow(cn.seg.sample)))
  ])
  
  imbalance.tmp<-imbalance
  delta<-0.05
  rna.hap.vec<-imbalance$haplotype
  hap.vec<-phased.dat.x$haplotype
  
  ## if no segments of allelic balance, use segment in greatest allelic balance
  if(length(unique(balanced.idx))==0&
     length(which(!c(1,nrow(cn.seg.sample))%in%balanced.seg$segment)>=3)){
    balanced.idx<-unique(phased.dat.x$segment[
      phased.dat.x$balance_percent==max(phased.dat.x$balance_percent,
                                        na.rm=TRUE)])
    balanced.idx<-balanced.idx[!is.na(balanced.idx)]
  }
  
  for(j in sort(unique(balanced.idx))){
    
    balance.idx<-which(sort(unique(balanced.idx))%in%c(j))
    
    imbalance.copy<-imbalance.tmp[c(unique(imbalanced.segment.overlap$rep1_idx[
      imbalanced.segment.overlap$rep2_idx==j])),]
    
    imbalance.copy<-imbalance.copy[!is.na(imbalance.copy$A)]
    
    left.idx<-imbalanced.segment.overlap$rep2_idx[
      imbalanced.segment.overlap$rep2_idx<j&
        !imbalanced.segment.overlap$rep2_idx%in%balanced.seg$segment&
        imbalanced.segment.overlap$rep2_idx>=max(c(balanced.idx[
          balance.idx-1],1),na.rm=TRUE)]
    
    offset<-1
    while(length(left.idx)==0&((balance.idx-offset)>0)){
      offset<-offset+1
      left.idx<-imbalanced.segment.overlap$rep2_idx[
        imbalanced.segment.overlap$rep2_idx<j&
          !imbalanced.segment.overlap$rep2_idx%in%balanced.seg$segment&
          imbalanced.segment.overlap$rep2_idx>=max(c(balanced.idx[
            balance.idx-offset],1),na.rm=TRUE)]
    }
    
    imbalance.left<-imbalance.tmp[unique(imbalanced.segment.overlap$rep1_idx[
      imbalanced.segment.overlap$rep2_idx%in%left.idx&
        !imbalanced.segment.overlap$rep2_idx%in%balanced.seg$segment]),]
    
    right.idx<-imbalanced.segment.overlap$rep2_idx[
      imbalanced.segment.overlap$rep2_idx>j&
        !imbalanced.segment.overlap$rep2_idx%in%balanced.seg$segment&
        imbalanced.segment.overlap$rep2_idx<=min(c(balanced.idx[
          balance.idx+1],nrow(cn.seg.sample)),na.rm=TRUE)]
    offset<-1
    while(length(right.idx)==0&(balance.idx+offset)<=nrow(cn.seg.sample)){
      offset<-offset+1
      right.idx<-imbalanced.segment.overlap$rep2_idx[
        imbalanced.segment.overlap$rep2_idx>j&
          !imbalanced.segment.overlap$rep2_idx%in%balanced.seg$segment&
          imbalanced.segment.overlap$rep2_idx<=min(c(balanced.idx[
            balance.idx+offset],nrow(cn.seg.sample)),na.rm=TRUE)]
    }
    
    imbalance.right<-imbalance.tmp[unique(imbalanced.segment.overlap$rep1_idx[
      imbalanced.segment.overlap$rep2_idx%in%right.idx&
        !imbalanced.segment.overlap$rep2_idx%in%balanced.seg$segment]),]
    
    if(nrow(imbalance.left)>0&nrow(imbalance.right)>0){
      aA<-median(imbalance.right$A)
      aB<-median(imbalance.right$B)
      
      likquant<-(min(abs(median(imbalance.left$A)-aA),
                     abs(median(imbalance.left$B)-aB))-min(
                       abs(median(imbalance.left$A)-aB),
                       abs(median(imbalance.left$B)-aA)))
      print(j)
      print(likquant)
      if(likquant>delta){
        print(j)
        print(likquant)
        imbalance.loc<-imbalance.copy[imbalance.copy$start==min(
          imbalance.copy$start)]
        if(nrow(imbalance.loc)==0){
          imbalance.loc<-imbalance.left[imbalance.left$start==max(
            imbalance.left$start)]
        }
        
        imbalance.rna.overlap<-determine_anchor_overlap(imbalance.loc,
                                                        imbalance.tmp)
        
        imbalance.tmp$A[
          min(imbalance.rna.overlap$rep2_idx):nrow(imbalance.tmp)]<-1-imbalance.tmp$A[
            min(imbalance.rna.overlap$rep2_idx):nrow(imbalance.tmp)]
        imbalance.tmp$B<-1-imbalance.tmp$A
        
        rna.hap.vec[
          min(imbalance.rna.overlap$rep2_idx):length(rna.hap.vec)]<-(-1)*rna.hap.vec[
            min(imbalance.rna.overlap$rep2_idx):length(rna.hap.vec)]
        
        
        imbalance.seg<-cn.seg.sample[j,]
        
        imbalance.overlap<-determine_anchor_overlap(imbalance.seg,
                                                    phased.dat.x)
        hap.vec[
          min(imbalance.overlap$rep2_idx):length(hap.vec)]<-(-1)*hap.vec[
            min(imbalance.overlap$rep2_idx):length(hap.vec)]
      }
    }
  }
  
  sub.file.exon.copy<-imbalance
  
  sub.file.exon.copy$RNA_AF<-sub.file.exon.copy$allelic_fraction
  sub.file.exon.copy$RNA_AF[
    rna.hap.vec==(-1)]<-1-sub.file.exon.copy$RNA_AF[
      rna.hap.vec==(-1)]
  
  sub.file.exon.copy$A<-sub.file.exon.copy$RNA_AF
  sub.file.exon.copy$B<-1-sub.file.exon.copy$RNA_AF
  
  phased.dat.x.copy<-phased.dat.x
  phased.dat.x.copy$haplotype<-hap.vec
  
  phased.dat.x.copy$phased_AF<-phased.dat.x.copy$allelic_fraction
  phased.dat.x.copy$phased_AF[
    phased.dat.x.copy$haplotype==(-1)]<-(1-phased.dat.x.copy$allelic_fraction[
      phased.dat.x.copy$haplotype==(-1)])
  norm.factor<-unique((
    phased.dat.x$normalized_coverage*phased.dat.x$phased_AF)/phased.dat.x$A)
  norm.factor<-norm.factor[!is.na(norm.factor)&!duplicated(norm.factor)]
  phased.dat.x.copy$A<-(phased.dat.x.copy$phased_AF*phased.dat.x.copy$normalized_coverage)/norm.factor[1]
  phased.dat.x.copy$B<-((1-phased.dat.x.copy$phased_AF)*phased.dat.x.copy$normalized_coverage)/norm.factor[1]
  
  ov.pur.sample<-ov.pur.ploid[ov.pur.ploid$tumor_submitter_id%in%ratio.files[i]]
  tmp.ploid<-as.numeric(ov.pur.sample$abs2_ploidy_WGS)
  tmp.pur<-as.numeric(ov.pur.sample$abs2_purity_WGS)
  corr.A<-unlist(phased.dat.x.copy$A*(0.5*tmp.ploid+(1/tmp.pur)-1)-(1/tmp.pur)+1)
  corr.B<-unlist(phased.dat.x.copy$B*(0.5*tmp.ploid+(1/tmp.pur)-1)-(1/tmp.pur)+1)
  
  phased.dat.x.copy$A_corr<-corr.A
  phased.dat.x.copy$B_corr<-corr.B
  
  ## correct the seg file
  phased.dat.x.copy$chr<-gsub("chr","",phased.dat.x.copy$chr)
  seg.overlap<-determine_anchor_overlap(cn.seg.x,phased.dat.x.copy)
  
  for(j in unique(seg.overlap$rep1_idx)){
    cn.seg.x$A_corr[seg.overlap$rep1_idx[
      seg.overlap$rep1_idx==j
    ]]<-mean(phased.dat.x.copy$A_corr[seg.overlap$rep2_idx[
      seg.overlap$rep1_idx==j]],na.rm=TRUE)
    cn.seg.x$B_corr[seg.overlap$rep1_idx[
      seg.overlap$rep1_idx==j]]<-mean(phased.dat.x.copy$B_corr[
        seg.overlap$rep2_idx[
          seg.overlap$rep1_idx==j]], na.rm=TRUE)
  }
  
  phased.cn.overlap<-determine_anchor_overlap(cn.seg.x,phased.dat.x.copy)
  phased.dat.x.plot<-phased.dat.x.copy[unique(phased.cn.overlap$rep2_idx),]
  
  p1<-ggplot(phased.dat.x.plot)+geom_point(aes(
    x=start/10e5,y=A_corr),color="grey",size=1)+
    geom_point(aes(x=start/10e5,y=B_corr),color="black",size=1)+
    geom_segment(data=cn.seg.x,aes(x = Start/10e5, y = B_corr,
                                   xend = End/10e5, yend = B_corr),
                 color="red")+
    geom_segment(data=cn.seg.x,aes(x = Start/10e5, y = A_corr,
                                   xend = End/10e5, yend = A_corr),
                 color="blue")+
    theme_classic()+
    scale_color_manual("allele",
                       breaks = c("A","B"),
                       values = c("grey","black"))+
    scale_y_continuous(transform=scales::pseudo_log_trans(base = 2),
                       #breaks=c(0,2**break.vec),
                       breaks=seq(0,max(phased.dat.x.copy$A_corr,
                                        phased.dat.x.copy$B_corr,na.rm=TRUE)))+
    theme(axis.line.x=element_blank(),axis.text.x=element_blank(),
          axis.ticks.x=element_blank(),
          axis.text.y=element_text(size=16,color="black"),
          #axis.text.x=element_text(size=16,color="black"),
          axis.title.y=element_text(size=16,color="black"),
          axis.title.x=element_blank(),
          legend.text=element_text(size=16),
          legend.title=element_text(size=16),
          strip.text=element_text(size=16),
          strip.background = element_blank())+
    ylab('Copy number')+
    #xlab('Position')+
    #xlim(0,max(phased.dat.x$end)/10e5)+
    scale_x_continuous(breaks = seq(0, max(phased.dat.x.plot$end),
                                    by = 10e6)/10e5,
                       oob = scales::oob_squish,
                       limits = c(0,max(phased.dat.x.plot$end/10e5)))
  
  p2<-ggplot(sub.file.exon.copy)+geom_point(aes(
    x=start/10e5,y=A),color="grey")+
    geom_point(aes(x=start/10e5,y=B),color="black")+
    theme_classic()+
    scale_color_manual("allele",
                       breaks = c("A","B"),
                       values = c("grey","black"))+
    scale_y_continuous(breaks=seq(0,1))+
    theme(axis.line.x=element_blank(),axis.text.x=element_blank(),
          axis.ticks.x=element_blank(),
          axis.text.y=element_text(size=16,color="black"),
          #axis.text.x=element_text(size=16,color="black"),
          axis.title.y=element_text(size=16,color="black"),
          axis.title.x=element_blank(),
          legend.text=element_text(size=16),
          legend.title=element_text(size=16),
          strip.text=element_text(size=16),
          strip.background = element_blank())+
    ylab('RNA allele fraction')#+
    #xlab('Position')+
    #xlim(0,max(phased.dat.x$end)/10e5)+
    # scale_x_continuous(breaks = seq(0, max(phased.dat.x.plot$end),
    #                                 by = 10e6)/10e5,
    #                    oob = scales::oob_squish,
    #                    limits = c(0,max(phased.dat.x.plot$end/10e5)))
  
  p3<-ggplot(cytobands.sub)+geom_rect(data=cytobands.sub,aes(
    xmin=start_mb, xmax=end_mb, ymin=0, ymax=0.1,
    fill=stain)) +
    theme_classic()+
    scale_fill_manual("stain",
                      breaks = c("gneg","gpos25",
                                 "gpos50","gpos75","gpos100",
                                 "acen","gvar","stalk"),
                      values = c("#010101","#bfbfbf","#808080",
                                 "#404040",
                                 "#000000","#e60000","#804000",
                                 "#e6e6e6"),
                      guide="none")+
    theme(axis.text.x=element_text(size=16,color="black"),
          axis.line.x=element_blank(),
          axis.text.y=element_blank(),
          axis.title=element_text(size=16,color="black"),
          legend.text=element_text(size=16),
          legend.title=element_text(size=16),
          strip.text=element_text(size=16),
          strip.background = element_blank(),
          axis.line.y=element_blank(),
          axis.ticks=element_blank())+
    ylab('')+
    xlab('Position (MB)')+
    scale_x_continuous(breaks = seq(0, max(phased.dat.x.plot$end),
                                    by = 10e6)/10e5,
                       oob = scales::oob_squish,
                       limits = c(0,max(phased.dat.x.plot$end/10e5)))
  
  cowplot::plot_grid(p1,p2,p3,nrow=3,align='v',axis='l',
                     rel_heights = c(2, 1, 0.5))
  
  # diagnostic plots of phasing
  dir.create(glue(
    "testplots/"))
  dir.create(glue("testplots/{cohort}"))
  ggsave(paste0(
    "testplots/",cohort,"/",
    ratio.files[i],"_DNA_segphase_with_RNA.pdf"),width=15,height=9)
  ggsave(paste0(
    "testplots/",cohort,"/",
    ratio.files[i],"_DNA_segphase_with_RNA.png"),width=15,height=9)
  
  cn.seg.out<-rbind(cn.segs[cn.segs$sample_id%in%ratio.files[i]&
                              !cn.segs$Chromosome%in%c("X")],
                    cn.seg.x)
  
  dir.create(glue(
    "{cohort}/RNA_correct_phase/"))
  dir.create(glue(
    "{cohort}/RNA_correct_phase/segments/"))
  dir.create(glue(
    "{cohort}/RNA_correct_phase/DNA_CN/"))
  dir.create(glue(
    "{cohort}/RNA_correct_phase/RNA_AF/"))
  write.table(cn.seg.out,
              glue("{cohort}/RNA_correct_phase/segments/review/recover/{ratio.files[i]}_CN_segments.txt"),
              sep='\t',quote=F,row.names=F)
  
  write.table(phased.dat.x.copy,
              glue("{cohort}/RNA_correct_phase/DNA_CN/review/recover/{ratio.files[i]}_RNA_phase.txt"),
              sep='\t',quote=F,row.names=F)
  
  write.table(sub.file.exon.copy,
              glue("{cohort}/RNA_correct_phase/RNA_AF/review/recover/{ratio.files[i]}_RNA_rephase.txt"),
              sep='\t',quote=F,row.names=F)
  
  sub.file<-sub.file.exon.copy[
    sub.file.exon.copy$position>=2781479&
      sub.file.exon.copy$position<=155701383]
  
  sub.file$group<-floor(sub.file$position/1)
  sub.file[,"A_mean_mb":=median(A,na.rm=TRUE),by=c("group")]
  sub.file[,"B_mean_mb":=median(B,na.rm=TRUE),by=c("group")]
  
  A_VAF<-median(sub.file$A_mean_mb,na.rm=TRUE)
  B_VAF<-median(sub.file$B_mean_mb,na.rm=TRUE)
  
  xist.overlap<-determine_anchor_overlap(sub.file,xist.locus)
  xist.af<-mean(sub.file$A[xist.overlap$rep1_idx],na.rm=TRUE)
  
  if(A_VAF>B_VAF){
    tmp.sub<-data.table(sample_id=ratio.files[i],
                        active_allele="A",
                        A_VAF=A_VAF,B_VAF=B_VAF,
                        xist_af=xist.af)
  }else if(A_VAF<B_VAF){
    tmp.sub<-data.table(sample_id=ratio.files[i],
                        active_allele="B",
                        A_VAF=A_VAF,B_VAF=B_VAF,
                        xist_af=xist.af)
  }else if(A_VAF==B_VAF){
    tmp.sub<-data.table(sample_id=ratio.files[i],
                        active_allele="unclear",
                        A_VAF=A_VAF,B_VAF=B_VAF,
                        xist_af=xist.af)
  }
  
  tmp.assign<-rbind(tmp.assign,tmp.sub)
  
}

dir.create(glue(
  "{cohort}/RNA_correct_phase/"))
dir.create(glue(
  "RNA_correct_phase/Xi_Xa_assign/"))
write.table(tmp.assign,
            glue("{cohort}/RNA_correct_phase/Xi_Xa_assign/{cohort}_segmental_X.txt"),
            sep='\t',quote=F,row.names=F)
