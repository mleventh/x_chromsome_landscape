library(data.table)
library(glue)
library(stringr)
library(ggplot2)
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
                default='OV_inocras'))))

cohort<-option_list$cohort

gencode<-fread("references/gencode.v25.annotation.gtf")

colnames(gencode)[c(1,4,5)]<-c("chr","start","end")
gencode$gene_name<-gsub(
  'gene_name \\\"|\\"',"",
  str_extract(gencode$V9,
              'gene_name \\"[0-9A-Za-z-\\.]+'))

gencode.exon<-gencode[gencode$V3%in%c("exon")&
                        gencode$chr%in%c("chrX"),]



cytobands<-fread("references/gBands.hg38.head.txt")
cytobands.sub<-cytobands[cytobands$chr%in%c("chrX")]
cytobands.sub$start_mb<-cytobands.sub$start/1e6
cytobands.sub$end_mb<-cytobands.sub$end/1e6

xist.locus<-gencode[gencode$gene_name%in%c("XIST")&
                      gencode$V3%in%c("gene")&
                      gencode$V2%in%c("HAVANA")]


for(cohort in cohort){
  segcompile<-fread(glue(
    "{cohort}/AS_CN_analyze/CN_annotated_segfiles.txt"))
  
  seg.x<-segcompile[
    segcompile$length>=1e6,]
  seg.x$roundA<-round(seg.x$A_corr)
  seg.x$roundB<-round(seg.x$B_corr)
  
  unique.round.count.a<-seg.x[,uniqueN(roundA),by=c("sample_id",
                                                    "Chromosome")]
  unique.vals.a<-seg.x[,unique(roundA),by=c("sample_id",
                                            "Chromosome")]
  
  unique.round.count.b<-seg.x[,uniqueN(roundB),by=c("sample_id",
                                                    "Chromosome")]
  unique.vals.b<-seg.x[,unique(roundB),by=c("sample_id",
                                            "Chromosome")]
  
  flat.examples<-unique.round.count.a[
    unique.round.count.a$V1==1&unique.round.count.b$V1==1,
    c("sample_id","Chromosome")]
  
  sample.table<-data.table()
  for(chrom in unique(segcompile$Chromosome)){
    zeros.a<-unique.vals.a$sample_id[unique.vals.a$V1==0&
                                       unique.vals.a$Chromosome%in%c(chrom)]
    zeros.b<-unique.vals.b$sample_id[unique.vals.b$V1==0&
                                       unique.vals.b$Chromosome%in%c(chrom)]
    
    ones.a<-unique.vals.a$sample_id[unique.vals.a$V1==1&
                                      unique.vals.a$Chromosome%in%c(chrom)]
    ones.b<-unique.vals.b$sample_id[unique.vals.b$V1==1&
                                      unique.vals.b$Chromosome%in%c(chrom)]
    
    twos.a<-unique.vals.a$sample_id[unique.vals.a$V1==2&
                                      unique.vals.a$Chromosome%in%c(chrom)]
    twos.b<-unique.vals.b$sample_id[unique.vals.b$V1==2&
                                      unique.vals.b$Chromosome%in%c(chrom)]
    
    threes.a<-unique.vals.a$sample_id[unique.vals.a$V1==3&
                                        unique.vals.a$Chromosome%in%c(chrom)]
    threes.b<-unique.vals.b$sample_id[unique.vals.b$V1==3&
                                        unique.vals.b$Chromosome%in%c(chrom)]
    
    fours.a<-unique.vals.a$sample_id[unique.vals.a$V1==4&
                                       unique.vals.a$Chromosome%in%c(chrom)]
    fours.b<-unique.vals.b$sample_id[unique.vals.b$V1==4&
                                       unique.vals.b$Chromosome%in%c(chrom)]
    
    
    zero.one<-unique(segcompile$sample_id[segcompile$sample_id%in%flat.examples$sample_id[
      flat.examples$Chromosome%in%c(chrom)]&
        ((segcompile$sample_id%in%zeros.a&
            segcompile$sample_id%in%ones.b)|
           (segcompile$sample_id%in%zeros.b&
              segcompile$sample_id%in%ones.a))])
    
    x.del.table<-data.table(chromosome=chrom,sample_id=zero.one,
                            A_count=1,B_count=0,
                            tumor=cohort)
    
    none.cols<-unique(segcompile$sample_id[
      segcompile$sample_id%in%flat.examples$sample_id[
        flat.examples$Chromosome%in%c(chrom)]&
        ((segcompile$sample_id%in%ones.a&
            segcompile$sample_id%in%ones.b))])
    
    none.samples<-data.table(chromosome=chrom,sample_id=none.cols,
                             A_count=1,B_count=1,
                             tumor=cohort)
    
    ## 2:2 samples
    two.cols<-unique(segcompile$sample_id[segcompile$sample_id%in%flat.examples$sample_id[
      flat.examples$Chromosome%in%c(chrom)]&
        ((segcompile$sample_id%in%twos.a&
            segcompile$sample_id%in%twos.b))])
    
    two.samples<-data.table(chromosome=chrom,sample_id=two.cols,
                            A_count=2,B_count=2,
                            tumor=cohort)
    
    
    # 1:2 samples
    one.two.cols<-unique(segcompile$sample_id[segcompile$sample_id%in%flat.examples$sample_id[
      flat.examples$Chromosome%in%c(chrom)]&
        ((segcompile$sample_id%in%twos.a&
            segcompile$sample_id%in%ones.b)|
           (segcompile$sample_id%in%twos.b&
              segcompile$sample_id%in%ones.a))])
    
    one.two.samples<-data.table(chromosome=chrom,sample_id=one.two.cols,
                                A_count=2,B_count=1,
                                tumor=cohort)
    
    ## 1:3 ratios
    one.three.cols<-unique(segcompile$sample_id[segcompile$sample_id%in%flat.examples$sample_id[
      flat.examples$Chromosome%in%c(chrom)]&
        ((segcompile$sample_id%in%threes.a&
            segcompile$sample_id%in%ones.b)|
           (segcompile$sample_id%in%threes.b&
              segcompile$sample_id%in%ones.a))])
    
    one.three.cols.table<-data.table(chromosome=chrom,sample_id=one.three.cols,
                                     A_count=3,B_count=1,
                                     tumor=cohort)
    
    zero.two<-unique(segcompile$sample_id[segcompile$sample_id%in%flat.examples$sample_id[
      flat.examples$Chromosome%in%c(chrom)]&
        ((segcompile$sample_id%in%zeros.a&
            segcompile$sample_id%in%twos.b)|
           (segcompile$sample_id%in%zeros.b&
              segcompile$sample_id%in%twos.a))])
    
    zero.two.table<-data.table(chromosome=chrom,sample_id=zero.two,
                               A_count=2,B_count=0,
                               tumor=cohort)
    
    zero.four<-unique(segcompile$sample_id[segcompile$sample_id%in%flat.examples$sample_id[
      flat.examples$Chromosome%in%c(chrom)]&
        ((segcompile$sample_id%in%zeros.a&
            segcompile$sample_id%in%fours.b)|
           (segcompile$sample_id%in%zeros.b&
              segcompile$sample_id%in%fours.a))])
    
    zero.four.table<-data.table(chromosome=chrom,sample_id=zero.four,
                                A_count=4,B_count=0,
                                tumor=cohort)
    
    sample.table<-rbind(sample.table,x.del.table,none.samples,two.samples,
                        one.two.samples,one.three.cols.table,zero.two.table,
                        zero.four.table)
  }
  
  dir.create(glue("{cohort}/CN_summary_dat/"))
  write.table(sample.table,glue("{cohort}/CN_summary_dat/{cohort}_copy_sample_table_all_chrom.txt"),
              sep='\t',quote=F,row.names=F)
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
  xi.13.brca<-fread(glue(
    "{cohort}/CN_summary_dat/{cohort}_one_three_samples.txt"))
  
  participant.dat<-fread(paste0("TCGA_terra_metadata/",
                                cohort,"_participant.tsv"))
  female.samples<-participant.dat$submitter_id[
    participant.dat$gender%in%c("female")]
  
  print(cohort)
  segdat<-segcompile
  segdat$active_x<-NA
  segdat$inactive_x<-NA
  segdat$Chromosome<-gsub("chr","",segdat$Chromosome)
  
  segdat.copy<-segdat
  sample.table<-fread(
    glue(
      "{cohort}/CN_summary_dat/{cohort}_copy_sample_table_all_chrom.txt"))
  sample.table.x<-sample.table[sample.table$chromosome%in%c("X")&
                                 gsub("-[0-9A-Z]+$","",sample.table$sample_id)%in%
                                 female.samples,]
  
  anno.list<-fread(glue(
    "{cohort}/RNA_correct_phase/Xi_Xa_assign/{cohort}_segmental_X.txt"))
  anno.list<-anno.list[gsub("-[0-9A-Z]+$","",
                            anno.list$sample_id)%in%female.samples,]
  
  direc.rna<-glue("{cohort}/ASE/")
  file.prna<-dir(direc.rna,pattern="chrX")
  
  direc.phase<-paste0("",cohort,"/AD_corrected_read_counts/refilter/")
  #direc.phase<-"/czlab/mleventh/TCGA_phase/OV_inocras/AD_corrected_read_counts/"
  file.phase<-dir(direc.phase)
  
  #filenames<-gsub("_RNA_VAF_at_DNA_locus_chrX.txt","",file.prna)
  filenames<-gsub(".RNA.chrX.hetSNP.AD.txt","",file.prna)
  filenames.phase<-gsub("_AD_corrected_read_counts.txt","",file.phase)
  
  file.phase.match<-file.phase[match(filenames,filenames.phase)]
  
  ratio.files<-filenames[!filenames%in%anno.list$sample_id&
                           !filenames%in%sample.table.x$sample_id&
                           gsub("-[0-9A-Z]+$","",filenames)%in%female.samples]

  
  flat.files<-unique(c(xi.01.brca$sample_id,xi.12.brca$sample_id,xi.11.brca$sample_id,
                    xi.22.brca$sample_id,xi.02.brca$sample_id
                    ))
  
  for(i in 1:nrow(anno.list)){
    new.cn<-fread(glue(
      "{cohort}/RNA_correct_phase/segments/{anno.list$sample_id[i]}_CN_segments.txt"))
    new.cn$Chromosome<-gsub("chr","",new.cn$Chromosome)
    
    if(anno.list$active_allele[i]=="A"){
      new.cn$active_x<-"A"
      new.cn$inactive_x<-"B"
    }else if(anno.list$active_allele[i]=="B"){
      new.cn$active_x<-"B"
      new.cn$inactive_x<-"A"
    }else{
      new.cn$active_x<-"unclear"
      new.cn$inactive_x<-"unclear"
    }
    
    segdat.copy<-segdat.copy[!segdat.copy$sample_id%in%new.cn$sample_id,]
    
    segdat.copy<-rbind(segdat.copy,new.cn)
    
  }
  

  for(i in 1:nrow(sample.table.x)){
    
      
    phase_file<-glue(
          '{cohort}/allelic_counts/eagle_out/{cohort}_X.vcf.gz')
      
      
      
      sub.file<-sample.table.x[i,]
      
      if(sub.file$B_count==0){
        if(mean(segdat.copy$A_corr[
          segdat.copy$sample_id%in%sub.file$sample_id&
          segdat.copy$Chromosome%in%c("X")],na.rm=TRUE)>mean(
            segdat.copy$B_corr[
              segdat.copy$sample_id%in%sub.file$sample_id&
              segdat.copy$Chromosome%in%c("X")],na.rm=TRUE)){
          segdat.copy$active_x[
            segdat.copy$sample_id%in%sub.file$sample_id]<-"A"
          segdat.copy$inactive_x[
            segdat.copy$sample_id%in%sub.file$sample_id]<-"B"
        }else if(mean(segdat.copy$A_corr[
          segdat.copy$sample_id%in%sub.file$sample_id&
          segdat.copy$Chromosome%in%c("X")],na.rm=TRUE)<mean(
            segdat.copy$B_corr[
              segdat.copy$sample_id%in%sub.file$sample_id&
              segdat.copy$Chromosome%in%c("X")],na.rm=TRUE)){
          segdat.copy$active_x[
            segdat.copy$sample_id%in%sub.file$sample_id]<-"B"
          segdat.copy$inactive_x[
            segdat.copy$sample_id%in%sub.file$sample_id]<-"A"
        }
        }else if(sub.file$A_count==sub.file$B_count){
        segdat.copy$active_x[
          segdat.copy$sample_id%in%sub.file$sample_id]<-"A"
        segdat.copy$inactive_x[
          segdat.copy$sample_id%in%sub.file$sample_id]<-"B"
      }else{
        if(file.exists(paste0(direc.rna,sub.file$sample_id,
                              ".RNA.chrX.hetSNP.AD.txt"))){
          sub.rna.file<-fread(paste0(direc.rna,sub.file$sample_id,
                                 ".RNA.chrX.hetSNP.AD.txt"))
        }else{
          next
        }
        
        if(file.exists(paste0(direc.phase,sub.file$sample_id,
                              "_AD_corrected_read_counts.txt"))){
          phased.dat<-fread(paste0(direc.phase,sub.file$sample_id,
                                   "_AD_corrected_read_counts.txt"))
        }else{
          next
        }
        
        namelist<-c('#CHROM','POS','ID','REF','ALT','QUAL',
                    'FILTER','INFO','FORMAT',sub.file$sample_id)
        
        header<-fread(phase_file,skip=33,select =namelist,nrows=0)
        
        if(sub.file$sample_id%in%colnames(header)){
          phase<-fread(phase_file,skip=33,select =namelist)
        }else if(!sub.file$sample_id%in%colnames(header)&
                 file.exists(glue(
                   '{cohort}/allelic_counts/eagle_out/{cohort}_X.vcf.gz'))){
          phase<-fread(glue(
            '{cohort}/allelic_counts/eagle_out/{cohort}_X.vcf.gz'),
            skip=33,select=namelist)
          
          if(!sub.file$sample_id%in%colnames(phase)){
            next
          }
        }else{
          next
        }
        
        
        
        if(file.exists(paste0(,cohort,"/allelic_counts/",
                                    sub.file$sample_id,"_AllelicReadCounts_1kGP.tsv.gz"))){
          allelic.counts<-fread(
            paste0(cohort,"/allelic_counts/",
                   sub.file$sample_id,"_AllelicReadCounts_1kGP.tsv.gz"))
        }else{
          next
        }
        allelic.x<-allelic.counts[allelic.counts$contig%in%c("chrX"),]
        allelic.x$totalCount_DNA<-allelic.x$refCount+allelic.x$altCount
        
        phase.het<-phase[phase[[sub.file$sample_id]]%in%c("1|0","0|1"),]
        
        sub.file.merge.dna<-merge(sub.rna.file,
                                  allelic.x[,c("contig","position",
                                               "refAllele","altAllele",
                                               "totalCount_DNA")],
                                  by=c("contig","position",
                                       "refAllele","altAllele"))
        
        merge.allele.counts<-merge(sub.file.merge.dna,
                                   phase.het[,
                                             c('#CHROM','POS','REF','ALT',
                                               sub.file$sample_id),
                                             with=FALSE],
                                   by.x=c('contig','position','refAllele',
                                          'altAllele'),
                                   by.y=c('#CHROM',"POS","REF","ALT"))
        
        merge.allele.counts$allelic_fraction<-merge.allele.counts$altCount/merge.allele.counts$totalCount
        merge.allele.counts$allelic_fraction[
          merge.allele.counts[[sub.file$sample_id]]%in%c("0|1")]<-merge.allele.counts$refCount[
            merge.allele.counts[[sub.file$sample_id]]%in%c("0|1")]/merge.allele.counts$totalCount[
              merge.allele.counts[[sub.file$sample_id]]%in%c("0|1")]
        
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
        
        imbalance<-sub.file.exon[sub.file.exon$position>2781479&
                                   sub.file.exon$position<155701383&
                                   (sub.file.exon$position<xist.locus$start|
                                      sub.file.exon$position>xist.locus$end)
        ]
        
        if(nrow(imbalance)>0){
          A_VAF<-median(imbalance$A,na.rm=TRUE)
          B_VAF<-median(imbalance$B,na.rm=TRUE)
          
          if(A_VAF>B_VAF){
            segdat.copy$active_x[
              segdat.copy$sample_id%in%sub.file$sample_id]<-"A"
            segdat.copy$inactive_x[
              segdat.copy$sample_id%in%sub.file$sample_id]<-"B"
          }else if(A_VAF<B_VAF){
            segdat.copy$active_x[
              segdat.copy$sample_id%in%sub.file$sample_id]<-"B"
            segdat.copy$inactive_x[
              segdat.copy$sample_id%in%sub.file$sample_id]<-"A"
          }else{
            segdat.copy$active_x[
              segdat.copy$sample_id%in%sub.file$sample_id]<-"unclear"
            segdat.copy$inactive_x[
              segdat.copy$sample_id%in%sub.file$sample_id]<-"unclear"
          }
        }else{
          next
        }
      }
    
  }
  
  
  for(i in 1:length(ratio.files)){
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
               '{cohort}/allelic_counts/eagle_out/{cohort}_X.vcf.gz'))){
      phase<-fread(glue(
        '{cohort}/allelic_counts/eagle_out/{cohort}_X.vcf.gz'),
        skip=33,select=namelist)
      
      if(!ratio.files[i]%in%colnames(phase)){
        next
      }
    }else{
      next
    }
    
    if(file.exists(paste0(cohort,"/allelic_counts/",
                          ratio.files[i],"_AllelicReadCounts_1kGP.tsv.gz"))){
      allelic.counts<-fread(
        paste0(cohort,"/allelic_counts/",
               ratio.files[i],"_AllelicReadCounts_1kGP.tsv.gz"))
    }else if(file.exists(paste0(cohort,"/allelic_counts/",
                                ratio.files[i],"_AllelicReadCounts_1kGP.tsv.gz"))){
      allelic.counts<-fread(
        paste0(cohort,"/allelic_counts/",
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
    
    if(nrow(imbalance)>0){
      A_VAF<-median(imbalance$A,na.rm=TRUE)
      B_VAF<-median(imbalance$B,na.rm=TRUE)
      
      if(A_VAF>B_VAF){
        segdat.copy$active_x[
          segdat.copy$sample_id%in%ratio.files[i]]<-"A"
        segdat.copy$inactive_x[
          segdat.copy$sample_id%in%ratio.files[i]]<-"B"
      }else if(A_VAF<B_VAF){
        segdat.copy$active_x[
          segdat.copy$sample_id%in%ratio.files[i]]<-"B"
        segdat.copy$inactive_x[
          segdat.copy$sample_id%in%ratio.files[i]]<-"A"
      }else{
        segdat.copy$active_x[
          segdat.copy$sample_id%in%ratio.files[i]]<-"unclear"
        segdat.copy$inactive_x[
          segdat.copy$sample_id%in%ratio.files[i]]<-"unclear"
      }
    }else{
      next
    }
  }
  
  segdat.copy.annotated<-segdat.copy[!is.na(segdat.copy$active_x),]  
  
  dir.create(glue("{cohort}/RNA_correct_phase/"))
  write.table(segdat.copy.annotated,glue(
    "{cohort}/RNA_correct_phase/CN_Xi_Xa_annotated_segments.txt"),
    sep='\t',quote=F,row.names=F)
  
}


