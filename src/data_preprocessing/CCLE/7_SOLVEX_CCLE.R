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
                default='CCLE_phase'),
    make_option(c("-p","--phasedirec"),type="character",
                  help="phasedirec"),
    make_option(c("-e","--eagle"),type="character",
                  help="eagle"),
    make_option(c("-r","--rna"),type="character",
                  help="rna"),
    make_option(c("-d","--counts"),type="character",
                help="counts"))))

cohort<-option_list$cohort
direc.phase<-option_list$phasedirec
phase_file<-option_list$eagle
direc.rna<-option_list$rna
counts.dir<-option_list$counts

cohort.seg<-cohort
direc<-direc.phase
files<-dir(direc,pattern="*.txt")

## Omics CN segments from DepMap
segfile<-fread("data/OmicsCNSegmentsWGS.csv")

##metadata file
ov.pur.ploid<-fread(glue("data/CCLE_phase.tsv"))

if(file.exists("AS_CN_analyze/review/recover/CN_annotated_segfiles.txt")){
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
  
  dir.create("AS_CN_analyze/")
  dir.create(glue("AS_CN_analyze/review/"))
  dir.create(glue("AS_CN_analyze/review/recover"))
  write.table(collected.segs,glue(
    "AS_CN_analyze/review/recover/CN_annotated_segfiles.txt"),
    sep='\t',quote=F,row.names=F)
  
  segcompile<-collected.segs

}else{
  segcompile<-fread("AS_CN_analyze/review/recover/CN_annotated_segfiles.txt")
}
segcompile$length<-abs(segcompile$End-segcompile$Start)
seg.x<-segcompile[segcompile$Chrom%in%c("chrX")&
                    segcompile$length>=1e6,]
seg.x$roundA<-round(seg.x$A)
seg.x$roundB<-round(seg.x$B)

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

dir.create(glue(
  "CN_summary_dat/"))
dir.create(glue(
  "CN_summary_dat/review/"))
dir.create(glue(
  "CN_summary_dat/review/recover/"))
write.table(data.table(sample_id=flat.examples.rev),glue(
  "CN_summary_dat/review/recover/flat_samples.txt"),
  sep='\t',row.names=FALSE,quote=F)

participant<-metadata

file.prna<-dir(direc.rna,pattern="chrX")

# direc.phase<-paste0("/czlab/mleventh/TCGA_phase/",
#                     cohort,"/AD_corrected_read_counts/refilter/")
#direc.phase<-"/czlab/mleventh/TCGA_phase/OV_inocras/AD_corrected_read_counts/"
file.phase<-dir(direc.phase)

#filenames<-gsub("_RNA_VAF_at_DNA_locus_chrX.txt","",file.prna)
filenames<-gsub(".RNA.chrX.hetSNP.AD.txt","",file.prna)
filenames.phase<-gsub("_AD_corrected_read_counts.txt","",file.phase)

file.phase.match<-file.phase[match(filenames,filenames.phase)]

# phase_file<-glue(
#   '/czdata/mleventh/TCGA_phase/{cohort}/allelic_counts/refilter/eagle_out/{cohort}_X.vcf.gz')
# # phase_file<-glue(
# #   '/czdata/mleventh/TCGA_phase/{cohort}/allelic_counts/eagle_outs/OV_complete_X.vcf.gz')

cn.segs<-fread(glue(
  "{cohort}/AS_CN_analyze/CN_annotated_segfiles.txt"))

## get the gencode v25 annotation
gencode<-fread("data/gencode.v25.annotation.gtf")

colnames(gencode)[c(1,4,5)]<-c("chr","start","end")
gencode$gene_name<-gsub(
  'gene_name \\\"|\\"',"",
  str_extract(gencode$V9,
              'gene_name \\"[0-9A-Za-z-\\.]+'))
#gencode$chr<-gsub("chr","",gencode$chr)

gencode.exon<-gencode[gencode$V3%in%c("exon","UTR")&
                        gencode$chr%in%c("chrX"),]
#ratio.files<-filenames[filenames%in%xi.12.brca$sample_id]
#ratio.files<-filenames[filenames%in%xi.01.brca$sample_id]

## test more complicated cases

flat.files<-fread(glue("CN_summary_dat/review/recover/flat_samples.txt"))
ratio.files<-filenames[
  !filenames%in%c(flat.files$sample)&
    filenames%in%participant$cell_line_name_stripped[
      participant$sex%in%c("female")
    ]]

## cytoband reference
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
#i=13 for BT549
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
  
  phased.dat$phased_AF<-(1-phased.dat$phased_AF)
  phased.dat$allelic_fraction<-(1-phased.dat$allelic_fraction)
  
  namelist<-c('#CHROM','POS','ID','REF','ALT','QUAL',
              'FILTER','INFO','FORMAT',ratio.files[i])
  
  header<-fread(phase_file,skip=33,select =namelist,nrows=0)
  
  if(ratio.files[i]%in%colnames(header)){
    phase<-fread(phase_file,skip=33,select =namelist)
  }else{
    next
  }
  
  allelic.counts<-fread(
    paste0(counts.dir,
           ratio.files[i],"_AllelicReadCounts_1kGP.tsv.gz"))
  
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
  overlaps.phase<-determine_anchor_overlap(merge.allele.counts,phased.dat.x[,c("chr","start","end"),
                                                                            with=FALSE])
  
  merge.allele.counts$haplotype<-1
  merge.allele.counts$haplotype[
    overlaps.phase$rep1_idx]<-phased.dat.x$haplotype[overlaps.phase$rep2_idx]
  
  merge.allele.counts$RNA_AF<-merge.allele.counts$allelic_fraction
  merge.allele.counts$RNA_AF[
    merge.allele.counts$haplotype==(-1)]<-1-merge.allele.counts$RNA_AF[
      merge.allele.counts$haplotype==(-1)]
  
  merge.allele.counts$A<-merge.allele.counts$RNA_AF
  merge.allele.counts$B<-1-merge.allele.counts$RNA_AF
  
  sub.file.filt<-merge.allele.counts[merge.allele.counts$totalCount>=5&
                                       merge.allele.counts$totalCount_DNA>=5#&
                                     #  merge.allele.counts$position>=2781479&
                                     #   merge.allele.counts$position<=155701383
  ]
  
  sub.exon<-determine_anchor_overlap(sub.file.filt,
                                     gencode.exon)
  
  sub.file.exon<-sub.file.filt[unique(sub.exon$rep1_idx),]
  
  ### find and correct putative flips after first 20 megabases
  imbalance<-sub.file.exon[sub.file.exon$position>2781479&
                             sub.file.exon$position<155701383&
                             (sub.file.exon$position<xist.locus$start|
                                sub.file.exon$position>xist.locus$end)#&
                           #(sub.file.exon$A>=0.8|
                           #sub.file.exon$A<=0.2)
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
  
  seg.overlap<-determine_anchor_overlap(cn.seg.sample[,c("Chromosome",
                                                         "Start","End"),
                                                      with=FALSE],
                                        phased.dat.x[,c("chr","start","end"),
                                                     with=FALSE])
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
    phased.dat.x$balance_percent>0.8]),]
  balanced.seg$segment<-unique(phased.dat.x$segment[
    phased.dat.x$balance_percent>0.8])
  balanced.seg<-balanced.seg[!is.na(balanced.seg$sample_id)]
  
  imbalance.rna.seg<-determine_anchor_overlap(imbalance[,c("chr","start","end"),with=FALSE],
                                              balanced.seg[,c("Chromosome","Start","End"),
                                                           with=FALSE])
  
  imbalanced.segment.overlap<-determine_anchor_overlap(imbalance[,c("chr","start","end"),with=FALSE],
                                                       cn.seg.sample[,c("Chromosome","Start","End"),
                                                                     with=FALSE])
  
  balanced.idx<-unique(balanced.seg$segment[
    which(!balanced.seg$segment%in%c(1,nrow(cn.seg.sample)))
  ])
  
  imbalance.tmp<-imbalance
  delta<-0.05
  rna.hap.vec<-imbalance$haplotype
  hap.vec<-phased.dat.x$haplotype
  
  ## if no segments of allelic balance, use segment in greatest allelic balance
  if(length(unique(balanced.idx))==0&
     length(which(!seq(1,nrow(cn.seg.sample))%in%balanced.seg$segment)>=3)){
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
        
        imbalance.rna.overlap<-determine_anchor_overlap(imbalance.loc[,c("chr","start","end"),
                                                                      with=FALSE],
                                                        imbalance.tmp[,c("chr","start","end"),
                                                                      with=FALSE])
        
        imbalance.tmp$A[
          min(imbalance.rna.overlap$rep2_idx):nrow(imbalance.tmp)]<-1-imbalance.tmp$A[
            min(imbalance.rna.overlap$rep2_idx):nrow(imbalance.tmp)]
        imbalance.tmp$B<-1-imbalance.tmp$A
        
        rna.hap.vec[
          min(imbalance.rna.overlap$rep2_idx):length(rna.hap.vec)]<-(-1)*rna.hap.vec[
            min(imbalance.rna.overlap$rep2_idx):length(rna.hap.vec)]
        
        
        imbalance.seg<-cn.seg.sample[j,]
        
        imbalance.overlap<-determine_anchor_overlap(imbalance.seg[,
                                                                  c("Chromosome","Start","End"),
                                                                  with=FALSE],
                                                    phased.dat.x[,c("chr","start","end"),
                                                                 with=FALSE])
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
    phased.dat.x$normalized_coverage*phased.dat.x$phased_AF)/phased.dat.x$B)
  norm.factor<-norm.factor[!is.na(norm.factor)&!duplicated(norm.factor)]
  phased.dat.x.copy$A<-(phased.dat.x.copy$phased_AF*phased.dat.x.copy$normalized_coverage)/norm.factor[1]
  phased.dat.x.copy$B<-((1-phased.dat.x.copy$phased_AF)*phased.dat.x.copy$normalized_coverage)/norm.factor[1]
  
  ## correct the seg file
  phased.dat.x.copy$chr<-gsub("chr","",phased.dat.x.copy$chr)
  seg.overlap<-determine_anchor_overlap(cn.seg.x[,c("Chromosome",
                                                    "Start","End"),
                                                 with=FALSE],phased.dat.x.copy[,c("chr","start","end"),
                                                                               with=FALSE])
  
  for(j in unique(seg.overlap$rep1_idx)){
    cn.seg.x$A[seg.overlap$rep1_idx[
      seg.overlap$rep1_idx==j
    ]]<-mean(phased.dat.x.copy$A[seg.overlap$rep2_idx[
      seg.overlap$rep1_idx==j]],na.rm=TRUE)
    cn.seg.x$B[seg.overlap$rep1_idx[
      seg.overlap$rep1_idx==j]]<-mean(phased.dat.x.copy$B[
        seg.overlap$rep2_idx[
          seg.overlap$rep1_idx==j]], na.rm=TRUE)
  }
  
  phased.cn.overlap<-determine_anchor_overlap(cn.seg.x[,c("Chromosome","Start","End"),
                                                       with=FALSE],
                                              phased.dat.x.copy[,c("chr","start","end"),
                                                                with=FALSE])
  phased.dat.x.plot<-phased.dat.x.copy[unique(phased.cn.overlap$rep2_idx),]
  
  p1<-ggplot(phased.dat.x.plot)+geom_point(aes(
    x=start/10e5,y=A),color="grey",size=1)+
    geom_point(aes(x=start/10e5,y=B),color="black",size=1)+
    geom_segment(data=cn.seg.x,aes(x = Start/10e5, y = B,
                                   xend = End/10e5, yend = B),
                 color="red")+
    geom_segment(data=cn.seg.x,aes(x = Start/10e5, y = A,
                                   xend = End/10e5, yend = A),
                 color="blue")+
    theme_classic()+
    scale_color_manual("allele",
                       breaks = c("A","B"),
                       values = c("grey","black"))+
    scale_y_continuous(transform=scales::pseudo_log_trans(base = 2),
                       #breaks=c(0,2**break.vec),
                       breaks=seq(0,max(phased.dat.x.copy$A,
                                        phased.dat.x.copy$B,na.rm=TRUE)))+
    theme(axis.line.x=element_blank(),axis.text.x=element_blank(),
          axis.ticks.x=element_blank(),
          axis.text.y=element_text(size=6,color="black"),
          #axis.text.x=element_text(size=16,color="black"),
          axis.title.y=element_text(size=6,color="black"),
          axis.title.x=element_blank(),
          legend.text=element_text(size=6),
          legend.title=element_text(size=6),
          strip.text=element_text(size=6),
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
          axis.text.y=element_text(size=6,color="black"),
          #axis.text.x=element_text(size=16,color="black"),
          axis.title.y=element_text(size=6,color="black"),
          axis.title.x=element_blank(),
          legend.text=element_text(size=6),
          legend.title=element_text(size=6),
          strip.text=element_text(size=6),
          strip.background = element_blank())+
    ylab('RNA allele fraction')+
    #xlab('Position')+
    #xlim(0,max(phased.dat.x$end)/10e5)+
    scale_x_continuous(breaks = seq(0, max(phased.dat.x.plot$end),
                                    by = 10e6)/10e5,
                       oob = scales::oob_squish,
                       limits = c(0,max(phased.dat.x.plot$end/10e5)))
  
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
    theme(axis.text.x=element_text(size=6,color="black"),
          axis.line.x=element_blank(),
          axis.text.y=element_blank(),
          axis.title=element_text(size=6,color="black"),
          legend.text=element_text(size=6),
          legend.title=element_text(size=6),
          strip.text=element_text(size=6),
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
  
  dir.create("X_chrom_deseq/")
  dir.create("testplots/")
  dir.create(glue(
    "testplots/{cohort}/"))
  ggsave(paste0(
    "testplots/",cohort,"/",
    ratio.files[i],"_DNA_segphase_with_RNA.pdf"),width=6.083333,height=3.322917)
  ggsave(paste0(
    "testplots/",cohort,"/",
    ratio.files[i],"_DNA_segphase_with_RNA.png"),width=6.083333,height=3.322917)
  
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
              glue("{cohort}/RNA_correct_phase/segments/{ratio.files[i]}_CN_segments.txt"),
              sep='\t',quote=F,row.names=F)
  
  write.table(phased.dat.x.copy,
              glue("{cohort}/RNA_correct_phase/DNA_CN/{ratio.files[i]}_RNA_phase.txt"),
              sep='\t',quote=F,row.names=F)
  
  write.table(sub.file.exon.copy,
              glue("{cohort}/RNA_correct_phase/RNA_AF/{ratio.files[i]}_RNA_rephase.txt"),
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
  "{cohort}/RNA_correct_phase/Xi_Xa_assign/"))
write.table(tmp.assign,
            glue("{cohort}/RNA_correct_phase/Xi_Xa_assign/{cohort}_segmental_X.txt"),
            sep='\t',quote=F,row.names=F)
