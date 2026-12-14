library(data.table)
library(ggplot2)
library(glue)
library(data.table)
library(patchwork)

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

# complex.dtold<-fread(
#   "/czlab/mleventh/TCGA_phase/X_chrom_deseq/recover/tumors_with_complex_events_withmet.txt")

complex.samples<-fread("/czlab/mleventh/TCGA_phase/X_chrom_deseq/TCGA_breakpoints/august_update/TCGA_CN_verified_breakpoints_chromothripsis_classify_stricter_bp_strandinfo.txt")
complex.samples<-complex.samples[!duplicated(complex.samples$sample_id)]

complex.all.bps<-fread("/czlab/mleventh/TCGA_phase/X_chrom_deseq/TCGA_breakpoints/august_update/TCGA_CN_verified_breakpoints_rescue_stricter_bp_strandinfo.txt")

escapees<-fread("/czdata/mleventh/X_escapee_dir/X_escape_genes_and_regions.txt")
escape<-escapees[escapees$`Reported XCI status`%in%c("Escape"),]

gencode<-fread("/czdata/References/GRCh38/gencode/gencode.v25.annotation.gtf")

colnames(gencode)[c(1,4,5)]<-c("chr","start","end")
gencode$gene_name<-gsub(
  'gene_name \\\"|\\"',"",
  stringr::str_extract(gencode$V9,
                       'gene_name \\"[0-9A-Za-z-\\.]+'))

xist.locus<-gencode[gencode$gene_name%in%escape$`Gene name`&
                      gencode$V3%in%c("gene")&
                      gencode$V2%in%c("HAVANA")]

gencode.exon<-gencode[gencode$V3%in%c("exon","UTR"
),]

anno.seg<-data.table()
for(cohort in unique(complex.samples$cohort)){
  # if(file.exists(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/recover/biallelic_dist_test/comprehensive_background/",
  #                       cohort,"_biallelic_complex_seg_annotated_comprehensive_test.txt"))){
  #   tmp.seg<-fread(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/recover/biallelic_dist_test/comprehensive_background/",
  #                         cohort,"_biallelic_complex_seg_annotated_comprehensive_test.txt"))
  # 
  if(file.exists(paste0("/czlab/taiqi/classify_sensitivity_update/corr1cnbp/",cohort,
                        "_0.9_control_11_newbp_update_gene_level_addsamples_corr1cnbp.csv"))){
    tmp.seg<-fread(paste0("/czlab/taiqi/classify_sensitivity_update/corr1cnbp/",cohort,
                          "_0.9_control_11_newbp_update_gene_level_addsamples_corr1cnbp.csv"))
    tmp.seg$cohort<-cohort
    anno.seg<-rbind(anno.seg,tmp.seg,fill=TRUE)
    
    # footprint.bps<-fread(paste0(
    #   "/czdata/mleventh/TCGA_phase/SV_full_filter/Merged_SV_tsv/footprint_anno/",
    #   cohort,"_footprints.txt"))
    # footprint.bps$cohort<-cohort
    # footprints<-rbind(footprints,footprint.bps)
    
  }
}

cohort.list<-c("ACC","BLCA","LGG","BRCA","CESC","CHOL","CRC","ESCA","GBM",
               "HNSC","KICH","KIRC","KIRP","LIHC","LUAD","LUSC","DLBC","MESO",
               "OV","PAAD","PCPG","SARC","SKCM",
               "STAD","THYM","THCA","UCS","UCEC","UVM")
total.recip<-data.table()
for(cohort in cohort.list){
  recip<-fread(paste0("TCGA_chromoplexy/footprint/",cohort,
                      "_bp_config_two_way_transloc_candidate_conservative_nolim_insert_remove.txt"))
  recip$cohort<-cohort
  total.recip<-rbind(total.recip,recip,fill=TRUE)
}

x.auto.recip<-total.recip[total.recip$chr%in%c("X")&!total.recip$chr_rearrange%in%c("X"),]

recip.biall<-anno.seg[anno.seg$sample_id%in%x.auto.recip$individual&
                        anno.seg$FDR_1xi1xa<0.1]

top.recip<-recip.biall[!recip.biall$gene%in%c("PUDP"),.N,by=c("sample_id")]

cohort.list<-c("ACC","BLCA","LGG","BRCA","CESC","CHOL","CRC","ESCA","GBM",
               "HNSC","KICH","KIRC","KIRP","LIHC","LUAD","LUSC","DLBC","MESO",
               "OV","PAAD","PCPG","SARC","SKCM",
               "STAD","THYM","THCA","UCS","UCEC","UVM")

sample.list<-data.table()
for(cohort in cohort.list){
  ov.pur.ploid<-fread(paste0("TCGA_terra_metadata/frozen/",cohort,".tsv"))
  ov.pur.ploid$cohort<-cohort
  
  if(c("abs2_manual_review_ploidy")%in%colnames(ov.pur.ploid)){
    ov.pur.ploid$abs2_ploidy_WGS<-as.numeric(ov.pur.ploid$abs2_manual_review_ploidy)
    ov.pur.ploid$abs2_purity_WGS<-as.numeric(ov.pur.ploid$abs2_manual_review_purity)
  }
  
  sample.list<-rbind(ov.pur.ploid,sample.list,fill=TRUE)
}


#cand.files<-fread("/czlab/mleventh/TCGA_phase/X_chrom_deseq/TCGA_breakpoints/TCGA_CN_verified_breakpoints_rescue_stricter_bp_strandinfo.txt")


# biallelic.id<-c("TCGA-25-1633-01A", "TCGA-34-8454-01A", 
#                 "TCGA-A2-A0T0-01A", "TCGA-AR-A24L-01A", "TCGA-BH-A0BF-01A", 
#                 "TCGA-BI-A20A-01A","TCGA-BR-8588-01A", "TCGA-EW-A1P5-01A"
#                 )

biallelic.id<-unique(top.recip$sample_id[top.recip$N>=2])

prev.cohort<-""
gene<-TRUE
for(id in unique(biallelic.id)){
  
  cohort<-unique(sample.list$cohort[
    sample.list$tumor_submitter_id%in%c(id)])
  
  cand.files<-fread(paste0("TCGA_chromoplexy/footprint/",cohort,
                           "_bp_config_two_way_transloc_candidate_conservative_nolim_insert_remove.txt"))
  cand.files$sample_id<-cand.files$individual
  cand.files$cohort<-unique(sample.list$cohort[
    sample.list$tumor_submitter_id%in%c(id)])
  cand.files$Chromosome<-cand.files$chr
  
  tmp.sample<-cand.files[cand.files$sample_id%in%c(id)]
  # chrom<-unique(tmp.sample$Chromosome[!tmp.sample$Chromosome%in%c("X")&
  #                                       tmp.sample$breakpoint_phase%in%c("Xi")])[1]
  
  chroms<-unique(c(tmp.sample$Chromosome[!tmp.sample$Chromosome%in%c("X")&
                                           tmp.sample$chr_rearrange%in%c("X")],
                  tmp.sample$chr_rearrange[!tmp.sample$chr_rearrange%in%c("X")&
                                             tmp.sample$Chromosome%in%c("X")]))
  
  for(chrom in chroms){
  print(id)
  print(chrom)

  if(!cohort%in%c("LGG")){
    phase_file<-glue(
      '/czdata/mleventh/TCGA_phase/{cohort}/allelic_counts/refilter/eagle_out/{cohort}_{chrom}.vcf.gz')
  }else{
    phase_file<-glue(
      '/czdata/mleventh/TCGA_phase/{cohort}/allelic_counts/eagle_outs/{cohort}_{chrom}.vcf.gz')
  }
  
  if(!prev.cohort%in%c(cohort)){
    
    direc.rna<-glue("/czlab/mleventh/TCGA_phase/{cohort}/ASE/")
    
    direc.phase<-paste0("/czlab/mleventh/TCGA_phase/",
                        cohort,"/AD_corrected_read_counts/refilter/")
    
  }
  
  
  if(file.exists(paste0(direc.rna,id,
                        ".RNA.chr",chrom,".hetSNP.AD.txt"))){
    sub.file<-fread(paste0(direc.rna,id,
                           ".RNA.chr",chrom,".hetSNP.AD.txt"))
  }else{
    next
  }
  
  namelist<-c('#CHROM','POS','ID','REF','ALT','QUAL',
              'FILTER','INFO','FORMAT',id)
  
  header<-fread(phase_file,skip=33,select =namelist,nrows=0)
  
  if(id%in%colnames(header)){
    phase<-fread(phase_file,skip=33,select =namelist)
  }else if(!id%in%colnames(header)&
           file.exists(glue(
             '/czdata/mleventh/TCGA_phase/{cohort}/allelic_counts/refilter/recover/eagle_out/{cohort}_{chrom}.vcf.gz'))){
    phase<-fread(glue(
      '/czdata/mleventh/TCGA_phase/{cohort}/allelic_counts/refilter/recover/eagle_out/{cohort}_{chrom}.vcf.gz'),
      skip=33,select=namelist)
    
    if(!id%in%colnames(phase)){
      next
    }
  }else{
    next
  }
  
  if(file.exists(paste0("/czdata/mleventh/TCGA_phase/",cohort,"/allelic_counts/refilter/",
                        id,"_AllelicReadCounts_1kGP.tsv.gz"))){
    allelic.counts<-fread(
      paste0("/czdata/mleventh/TCGA_phase/",cohort,"/allelic_counts/refilter/",
             id,"_AllelicReadCounts_1kGP.tsv.gz"))
  }else if(file.exists(paste0("/czdata/mleventh/TCGA_phase/",cohort,
                              "/allelic_counts/refilter/",
                              id,".AllelicReadCounts_1kGP.tsv.gz"))){
    allelic.counts<-fread(
      paste0("/czdata/mleventh/TCGA_phase/",cohort,"/allelic_counts/refilter/",
             id,".AllelicReadCounts_1kGP.tsv.gz"))
  }else if(file.exists(paste0("/czdata/mleventh/TCGA_phase/",cohort,
                              "/allelic_counts/refilter/recover/",
                              id,"_AllelicReadCounts_1kGP.tsv.gz"))){
    allelic.counts<-fread(
      paste0("/czdata/mleventh/TCGA_phase/",cohort,"/allelic_counts/refilter/recover/",
             id,"_AllelicReadCounts_1kGP.tsv.gz"))
  }else{
    next
  }
  
  if(file.exists(paste0(direc.phase,id,
                        "_AD_corrected_read_counts.txt"))){
    phased.dat<-fread(paste0(direc.phase,id,
                             "_AD_corrected_read_counts.txt"))
    colnames(phased.dat)[1:3]<-c("chr","start","end")
  }else{
    next
  }
  
  
  allelic.x<-allelic.counts[allelic.counts$contig%in%c(paste0("chr",chrom)),]
  allelic.x$totalCount_DNA<-allelic.x$refCount+allelic.x$altCount
  
  phase.het<-phase[phase[[id]]%in%c("1|0","0|1"),]
  
  sub.file.merge.dna<-merge(sub.file,
                            allelic.x[,c("contig","position",
                                         "refAllele","altAllele",
                                         "totalCount_DNA")],
                            by=c("contig","position",
                                 "refAllele","altAllele"))
  
  merge.allele.counts<-merge(sub.file.merge.dna,
                             phase.het[,
                                       c('#CHROM','POS','REF','ALT',
                                         id),
                                       with=FALSE],
                             by.x=c('contig','position','refAllele',
                                    'altAllele'),
                             by.y=c('#CHROM',"POS","REF","ALT"))
  
  merge.allele.counts$allelic_fraction<-merge.allele.counts$altCount/merge.allele.counts$totalCount
  merge.allele.counts$allelic_fraction[
    merge.allele.counts[[id]]%in%c("0|1")]<-merge.allele.counts$refCount[
      merge.allele.counts[[id]]%in%c("0|1")]/merge.allele.counts$totalCount[
        merge.allele.counts[[id]]%in%c("0|1")]
  
  merge.allele.counts$start<-merge.allele.counts$position
  merge.allele.counts$end<-merge.allele.counts$position
  merge.allele.counts$chr<-merge.allele.counts$contig
  
  colnames(phased.dat)[1:3]<-c("chr","start","end")
  
  phased.dat.x<-phased.dat[phased.dat$chr%in%c(paste0("chr",chrom)),]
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
                                       merge.allele.counts$totalCount_DNA>=10#&
                                     #  merge.allele.counts$position>=2781479&
                                     #   merge.allele.counts$position<=155701383
  ]
  
  sub.exon<-determine_anchor_overlap(sub.file.filt,
                                     gencode.exon)
  
  sub.file.exon<-sub.file.filt[unique(sub.exon$rep1_idx),]
  
  escapee.overlap<-determine_anchor_overlap(sub.file.exon,xist.locus)
  
  sub.file.exon.noe<-sub.file.exon[which(!seq(1,nrow(sub.file.exon))%in%
                                           (unique(escapee.overlap$rep1_idx))),]
  
  ### find and correct putative flips after first 20 megabases
  phased.x.rna<-sub.file.exon.noe#[sub.file.exon.noe$position>2781479&
                                  #  sub.file.exon.noe$position<155701383#&
                                  # (sub.file.exon.noe$position<xist.locus$start|
                                  #   sub.file.exon.noe$position>xist.locus$end)#&
                                  #(sub.file.exon$A>=0.8|
                                  #sub.file.exon$A<=0.2)
  #]
  
  phased.x.rna$CONTIG<-phased.x.rna$contig
  phased.x.rna$START<-phased.x.rna$position
  phased.x.rna$END<-phased.x.rna$position
  
  
  cytobands<-fread("/czdata/References/GRCh38/gBands.hg38.head.txt")
  cytobands.sub<-cytobands[cytobands$chr%in%c("chr",chrom)]
  cytobands.sub$start_mb<-cytobands.sub$start/1e6
  cytobands.sub$end_mb<-cytobands.sub$end/1e6
  
  # if(!c("Start")%in%colnames(tmp.samp)){
  #   tmp.samp$Start<-tmp.samp$start
  #   tmp.samp$End<-tmp.samp$end
  # }
  
  ## bring in the DNA and rearrangement data
  
  bkpt.format<-fread('/czlab/mleventh/TCGA_phase/X_chrom_deseq/TCGA_breakpoints/august_update/TCGA_CN_verified_breakpoints_rescue_stricter_bp_strandinfo.txt')
  #interest.sample<-c("TCGA-2G-AAF0-01A")
  
  bkpt.interest<-bkpt.format[bkpt.format$sample_id%in%c(id),]
  
  colnames(bkpt.interest)[c(1,2,7,8,9)]<-c("chr","pos","str",
                                           "chr_rearrange","pos_rearrange")
  
  x.breaks<-bkpt.interest[bkpt.interest$chr%in%c(chrom),
                          c("chr","pos","str","chr_rearrange",
                            "pos_rearrange","breakpoint_type","breakpoint_phase")]
  x.breaks<-x.breaks[order(x.breaks$pos)]
  
  
  phased.dat<-fread(paste0(
      "/czlab/mleventh/TCGA_phase/",cohort,
      "/AD_corrected_read_counts/refilter/",id,
      "_AD_corrected_read_counts.txt"))
  
  phased.x<-phased.dat[phased.dat$CONTIG%in%c(paste0("chr",chrom),chrom),]
  
  phased.x$bin_100kb<-floor(phased.x$START/1e5)
  
  ov.pur.ploid<-fread(paste0("TCGA_terra_metadata/frozen/",cohort,".tsv"))
  
  if(c("abs2_manual_review_ploidy")%in%colnames(ov.pur.ploid)){
    ov.pur.ploid$abs2_ploidy_WGS<-as.numeric(ov.pur.ploid$abs2_manual_review_ploidy)
    ov.pur.ploid$abs2_purity_WGS<-as.numeric(ov.pur.ploid$abs2_manual_review_purity)
  }
  
  sample.pur<-ov.pur.ploid[ov.pur.ploid$tumor_submitter_id%in%c(id)]
  
  tmp.ploid<-as.numeric(sample.pur$abs2_ploidy_WGS)
  tmp.pur<-as.numeric(sample.pur$abs2_purity_WGS)
  corr.A<-unlist(phased.x$A*(0.5*tmp.ploid+(1/tmp.pur)-1)-(1/tmp.pur)+1)
  corr.B<-unlist(phased.x$B*(0.5*tmp.ploid+(1/tmp.pur)-1)-(1/tmp.pur)+1)
  
  phased.x$A_corr<-corr.A
  phased.x$B_corr<-corr.B
  
  phased.x[,c("A_100kb", "B_100kb") := 
             list(median(A_corr,na.rm=TRUE), median(B_corr,na.rm=TRUE)),
           by=c("bin_100kb")]
  
  phased.x.100kb<-phased.x[!duplicated(phased.x$bin_100kb)]
  
  phased.x<-phased.x.100kb
  phased.x$Xa<-phased.x$A_100kb
  phased.x$Xi<-phased.x$B_100kb
  
  phased.x.rna$Xa<-phased.x.rna$A
  phased.x.rna$Xi<-phased.x.rna$B
  
  cytobands<-fread("/czdata/References/GRCh38/gBands.hg38.head.txt")
  cytobands.sub<-cytobands[cytobands$chr%in%c(paste0("chr",chrom))]
  cytobands.sub$start_mb<-cytobands.sub$start/1e6
  cytobands.sub$end_mb<-cytobands.sub$end/1e6
  
  prev.cohort<-cohort
  
  #tmp.samp$plot_position<-((tmp.samp$start+tmp.samp$end)/2)/10e5
  
  x.breaks$x_end<-x.breaks$pos_rearrange
  x.breaks$x_end[
    which(x.breaks$chr!=x.breaks$chr_rearrange&
            !is.na(x.breaks$chr_rearrange))]<-x.breaks$pos[
              which(x.breaks$chr!=x.breaks$chr_rearrange&
                      !is.na(x.breaks$chr_rearrange))]+5e6
  x.breaks$x_end[
    which(x.breaks$chr!=x.breaks$chr_rearrange&
            !is.na(x.breaks$chr_rearrange)&
            x.breaks$str==1)]<-x.breaks$pos[
              which(x.breaks$chr!=x.breaks$chr_rearrange&
                      !is.na(x.breaks$chr_rearrange)&
                      x.breaks$str==1)]-5e6
  
  x.breaks$type<-"intra-chromosomal"
  x.breaks$type[which(x.breaks$chr!=x.breaks$chr_rearrange&
                        !is.na(x.breaks$chr_rearrange))]<-"inter-chromosomal"
  
  p2<-ggplot(x.breaks)+
    geom_vline(
      data = x.breaks[x.breaks$breakpoint_type%in%c("rearrangement")&
                        x.breaks$str==0&
                        x.breaks$type%in%c("inter-chromosomal")&
                        (x.breaks$breakpoint_phase%in%c("Xa","Unphased")|
                           is.na(x.breaks$breakpoint_phase))],
      aes(
        xintercept = pos/10e5#, y = 1, 
        #xend = x_end/10e5, yend = 1,
      ),
      color = "red",
      #curvature = -0.2,
      linewidth = 1,
      inherit.aes = FALSE
    ) +
    geom_vline(
      data = x.breaks[x.breaks$breakpoint_type%in%c("rearrangement")&
                        x.breaks$str==1&
                        x.breaks$type%in%c("inter-chromosomal")&
                        (x.breaks$breakpoint_phase%in%c("Xa","Unphased"))],
      aes(
        xintercept = pos/10e5#, y = 1, 
        #xend = x_end/10e5, yend = 1
      ),
      color = "blue",
      #curvature = 0.2,
      linewidth = 1,
      inherit.aes = FALSE
    ) +
    geom_curve(
      data = x.breaks[x.breaks$breakpoint_type%in%c("rearrangement")&
                        x.breaks$type%in%c("intra-chromosomal")&
                        (x.breaks$breakpoint_phase%in%c("Xa","Unphased"))],
      aes(
        x = pos/10e5, y = 1, 
        xend = x_end/10e5, yend = 1
      ),
      color="orange",
      curvature = 0.2,
      linewidth = 1,
      inherit.aes = FALSE
    ) +
    theme_classic()+
    # geom_text(data=tmp.samp,
    #           aes(x = as.numeric(plot_position), y = 1, label = gene, angle = 45), 
    #           hjust = 0, 
    #           vjust = -1, 
    #           size = 6/.pt
    # ) +
    scale_y_continuous(expand = expansion(mult = c(0.2, 0.2))) +
    coord_cartesian(clip = "off")+
    theme(axis.line.x=element_blank(),axis.text.x=element_blank(),
          axis.ticks.x=element_blank(),
          axis.text.y=element_blank(),
          axis.ticks.y=element_blank(),
          axis.line.y=element_blank(),
          #axis.text.x=element_text(size=16,color="black"),
          axis.title.y=element_blank(),
          axis.title.x=element_blank(),
          legend.text=element_text(size=6),
          legend.title=element_text(size=6),
          #strip.text=element_text(size=16),
          strip.background = element_blank())+
    #ylab('Copy number')+
    #xlab('Position')+
    #xlim(0,max(phased.dat.x$end)/10e5)+
    scale_x_continuous(breaks = seq(0, max(phased.x$END),
                                    by = 10e6)/10e5,
                       oob = scales::oob_squish,
                       limits = c(0,max(phased.x$END/10e5)))
  
  p1<-ggplot(phased.x)+geom_point(aes(
    x=START/10e5,y=Xa),color="black",size=0.1)+
    # geom_segment(data=cn.seg.x,aes(x = Start/10e5, y = round(A_corr),
    #                                xend = End/10e5, yend = round(A_corr)),
    #              color="red")+
    # geom_segment(data=cn.seg.x,aes(x = Start/10e5, y = round(B_corr),
    #                                xend = End/10e5, yend = round(B_corr)),
    #              color="blue")+
    # geom_vline(xintercept=x.breaks$pos[
    #   x.breaks$breakpoint_type%in%c("CN changepoint")&
    #     x.breaks$breakpoint_phase%in%c("Xa")]/10e5,color="black",
    #   alpha=0.5)+
    # geom_vline(xintercept=x.breaks$pos[x.breaks$str%in%c("1")]/10e5,color="grey",
    #            alpha=0.5)+
    theme_classic()+
    scale_color_manual("allele",
                       breaks = c("Xa"),
                       values = c("black"))+
    scale_y_continuous(transform=scales::pseudo_log_trans(base = 2),
                       limits=c(0,max(c(max(phased.x$Xa,
                                            phased.x$Xi,na.rm=TRUE),1),na.rm=TRUE)),
                       #breaks=c(0,2**break.vec),
                       # breaks=seq(0,max(phased.x$Xa,
                       #                  phased.x$Xi,na.rm=TRUE)))+
                       breaks=seq(0,max(c(max(phased.x$Xa,
                                              phased.x$Xi,na.rm=TRUE),1))))+
    theme(axis.line.x=element_blank(),axis.text.x=element_blank(),
          axis.ticks.x=element_blank(),
          axis.text.y=element_text(size=6,color="black"),
          #axis.text.x=element_text(size=16,color="black"),
          axis.title.y=element_text(size=6,color="black"),
          axis.title.x=element_blank(),
          legend.text=element_text(size=6),
          legend.title=element_text(size=6),
          strip.text=element_text(size=16),
          strip.background = element_blank())+
    ylab('Copy number')+
    #xlab('Position')+
    #xlim(0,max(phased.dat.x$end)/10e5)+
    scale_x_continuous(breaks = seq(0, max(phased.x$END),
                                    by = 10e6)/10e5,
                       oob = scales::oob_squish,
                       limits = c(0,max(phased.x$END/10e5)))
  
  p4<-ggplot(x.breaks)+
    geom_vline(
      data = x.breaks[x.breaks$breakpoint_type%in%c("rearrangement")&
                        x.breaks$str==0&
                        x.breaks$type%in%c("inter-chromosomal")&
                        (x.breaks$breakpoint_phase%in%c("Xi","Unphased"))],
      aes(
        xintercept = pos/10e5#, y = 1, 
        #xend = x_end/10e5, yend = 1,
        
      ),
      color = "red",
      #curvature = -0.2,
      linewidth = 1,
      inherit.aes = FALSE
    ) +
    geom_vline(
      data = x.breaks[x.breaks$breakpoint_type%in%c("rearrangement")&
                        x.breaks$str==1&
                        x.breaks$type%in%c("inter-chromosomal")&
                        (x.breaks$breakpoint_phase%in%c("Xi","Unphased"))],
      aes(
        xintercept = pos/10e5#, y = 1, 
        #xend = x_end/10e5, yend = 1
        
      ),
      color = "blue",
      curvature = 0.2,
      linewidth = 1,
      inherit.aes = FALSE
    ) +
    geom_curve(
      data = x.breaks[x.breaks$breakpoint_type%in%c("rearrangement")&
                        x.breaks$type%in%c("intra-chromosomal")&
                        (x.breaks$breakpoint_phase%in%c("Xi","Unphased"))],
      aes(
        x = pos/10e5, y = 1, 
        xend = x_end/10e5, yend = 1
      ),
      color="orange",
      #curvature = 0.2,
      linewidth = 1,
      inherit.aes = FALSE
    ) +
    theme_classic()+
    scale_y_continuous(expand = expansion(mult = c(0.2, 0.2))) +
    coord_cartesian(clip = "off")+
    theme(axis.line.x=element_blank(),axis.text.x=element_blank(),
          axis.ticks.x=element_blank(),
          axis.text.y=element_blank(),
          axis.ticks.y=element_blank(),
          axis.line.y=element_blank(),
          #axis.text.x=element_text(size=16,color="black"),
          axis.title.y=element_blank(),
          axis.title.x=element_blank(),
          legend.text=element_text(size=6),
          legend.title=element_text(size=6),
          strip.text=element_text(size=16),
          strip.background = element_blank())+
    ylab('Copy number')+
    #xlab('Position')+
    #xlim(0,max(phased.dat.x$end)/10e5)+
    scale_x_continuous(breaks = seq(0, max(phased.x$END),
                                    by = 10e6)/10e5,
                       oob = scales::oob_squish,
                       limits = c(0,max(phased.x$END/10e5)))
  
  p5<-ggplot(phased.x)+
    geom_point(aes(
      x=START/10e5,y=Xi),color="grey",size=0.1)+
    theme_classic()+
    scale_color_manual("allele",
                       breaks = c("Xi"),
                       values = c("grey"))+
    scale_y_continuous(transform=scales::pseudo_log_trans(base = 2),
                       #breaks=c(0,2**break.vec),
                       limits=c(0,max(c(max(phased.x$Xa,
                                            phased.x$Xi,na.rm=TRUE),1),na.rm=TRUE)),
                       breaks=seq(0,max(c(max(phased.x$Xa,
                                              phased.x$Xi,na.rm=TRUE),1),na.rm=TRUE)))+
    theme(axis.line.x=element_blank(),axis.text.x=element_blank(),
          axis.ticks.x=element_blank(),
          axis.text.y=element_text(size=6,color="black"),
          #axis.text.x=element_text(size=16,color="black"),
          axis.title.y=element_text(size=6,color="black"),
          axis.title.x=element_blank(),
          legend.text=element_text(size=6),
          legend.title=element_text(size=6),
          strip.text=element_text(size=16),
          strip.background = element_blank())+
    ylab('Copy number')+
    #xlab('Position')+
    #xlim(0,max(phased.dat.x$end)/10e5)+
    scale_x_continuous(breaks = seq(0, max(phased.x$END),
                                    by = 10e6)/10e5,
                       oob = scales::oob_squish,
                       limits = c(0,max(phased.x$END/10e5)))
  
  p3<-ggplot(cytobands.sub)+geom_rect(data=cytobands.sub,aes(
    xmin=start_mb, xmax=end_mb, ymin=0, ymax=0.1,
    fill=stain),color="black") +
    theme_classic()+
    scale_fill_manual("stain",
                      breaks = c("gneg","gpos25",
                                 "gpos50","gpos75","gpos100",
                                 "acen","gvar","stalk"),
                      values = c("white","#bfbfbf","#808080",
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
    scale_x_continuous(breaks = seq(0, max(phased.x$END),
                                    by = 10e6)/10e5,
                       oob = scales::oob_squish,
                       limits = c(0,max(phased.x$END/10e5)))
  
  p6<-ggplot(phased.x.rna)+
    geom_point(aes(
      x=START/10e5,y=Xa),color="black",size=0.1)+
    geom_point(aes(
      x=START/10e5,y=Xi),color="grey",size=0.1)+
    theme_classic()+
    scale_color_manual("allele",
                       breaks = c("Xa","Xi"),
                       values = c("black","grey"))+
    scale_y_continuous(limits=c(0,1)
                       #,breaks=seq(0,1,0.1)
    )+
    coord_cartesian(clip = "off") +
    theme(axis.line.x=element_blank(),axis.text.x=element_blank(),
          axis.ticks.x=element_blank(),
          axis.text.y=element_text(size=6,color="black"),
          #axis.text.x=element_text(size=16,color="black"),
          axis.title.y=element_text(size=6,color="black"),
          axis.title.x=element_blank(),
          legend.text=element_text(size=6),
          legend.title=element_text(size=6),
          strip.text=element_text(size=16),
          strip.background = element_blank())+
    ylab('RNA allele\nfraction')+
    #xlab('Position')+
    #xlim(0,max(phased.dat.x$end)/10e5)+
    scale_x_continuous(breaks = seq(0, max(phased.x$END),
                                    by = 10e6)/10e5,
                       oob = scales::oob_squish,
                       limits = c(0,max(phased.x$END/10e5)))
  
  (p2/p1/p4/p5/p6/p3) + plot_layout(heights = c(0.2,1,0.2,1, 1,0.1))
  
  
  # (p5/p3) + plot_layout(heights = c(1.5,0.05))
  
  
  ggsave(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/chromothripsis_review/RNA/bygene/autosome/",
                id,"_",chrom,"_RNA_biallelic.pdf"),width=3.395833,height=2.833333)
  ggsave(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/chromothripsis_review/RNA/bygene/autosome/",
                id,"_",chrom,"_RNA_biallelic.png"),width=3.395833,height=2.833333)
  }
  
}
