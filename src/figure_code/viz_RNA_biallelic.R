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

escapees<-fread("/czdata/mleventh/X_escapee_dir/X_escape_genes_and_regions.txt")
escape<-escapees[escapees$`Reported XCI status`%in%c("Escape"),]

gencode.synonyms<-fread("ref/gencode_gene_synonyms.txt")

gencode.syn.escape<-gencode.synonyms[gencode.synonyms$`Gene Synonym`%in%escape$`Gene name`]

more.escapees<-fread("/czlab/taiqi/refine_pipline/gene_specific_comparison_summary.csv")

gencode<-fread("/czdata/References/GRCh38/gencode/gencode.v25.annotation.gtf")

colnames(gencode)[c(1,4,5)]<-c("chr","start","end")
gencode$gene_name<-gsub(
  'gene_name \\\"|\\"',"",
  stringr::str_extract(gencode$V9,
                       'gene_name \\"[0-9A-Za-z-\\.]+'))

xist.locus<-gencode[(gencode$gene_name%in%escape$`Gene name`|
                       gencode$gene_name%in%more.escapees$gene|
                       gencode$gene_name%in%gencode.syn.escape$`Gene name`)&
                      gencode$V3%in%c("gene")&
                      gencode$V2%in%c("HAVANA")]

gencode.exon<-gencode[gencode$V3%in%c("exon","UTR"
                                      ),]

cohort.list<-c("ACC","BLCA","LGG","BRCA","CESC","CHOL","CRC","ESCA","GBM",
               "HNSC","KICH","KIRC","KIRP","LIHC","LUAD","LUSC","DLBC","MESO",
               "OV","PAAD","PCPG","SARC","SKCM",
               "STAD","THYM","THCA","UCS","UCEC","UVM")
anno.seg<-data.table()

# cand.files<-dir("/czlab/taiqi/classify_sensitivity_update/",
#                 pattern="0.9_control_11_newbp_update_gene_level_addsamples")

cand.files<-dir("/czlab/taiqi/refine_pipline/",
                pattern="_0.9_cf_corr_filter_all_potential_escape.csv")
for(cohort in cohort.list){
  # if(file.exists(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/recover/biallelic_dist_test/comprehensive_background/",
  #                       cohort,"_biallelic_complex_seg_annotated_comprehensive_test.txt"))){
  #   tmp.seg<-fread(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/recover/biallelic_dist_test/comprehensive_background/",
  #                         cohort,"_biallelic_complex_seg_annotated_comprehensive_test.txt"))
  #   
  #   tmp.seg$cohort<-cohort
  #   anno.seg<-rbind(anno.seg,tmp.seg,fill=TRUE)
  #   
  #   # footprint.bps<-fread(paste0(
  #   #   "/czdata/mleventh/TCGA_phase/SV_full_filter/Merged_SV_tsv/footprint_anno/",
  #   #   cohort,"_footprints.txt"))
  #   # footprint.bps$cohort<-cohort
  #   # footprints<-rbind(footprints,footprint.bps)
  #   
  # }
  
  # if(file.exists(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/recover/biallelic_dist_test/gene_escapees_by_sample/",
  #                       cohort,"_escapees_by_sample.txt"))){
  #   tmp.seg<-fread(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/recover/biallelic_dist_test/gene_escapees_by_sample/",
  #                         cohort,"_escapees_by_sample.txt"))
  #   
  #   tmp.seg$cohort<-cohort
  #   anno.seg<-rbind(anno.seg,tmp.seg,fill=TRUE)
  #   
  #   # footprint.bps<-fread(paste0(
  #   #   "/czdata/mleventh/TCGA_phase/SV_full_filter/Merged_SV_tsv/footprint_anno/",
  #   #   cohort,"_footprints.txt"))
  #   # footprint.bps$cohort<-cohort
  #   # footprints<-rbind(footprints,footprint.bps)
  #   
  # }
  
  
  # in.cand<-fread(paste0(
  #   "/czlab/mleventh/TCGA_phase/X_chrom_deseq/recover/biallelic_dist_test/gene_escapees_by_cohort/",
  #   cohort,"_escapees_by_cohort.txt"))
  
  # if(file.exists(paste0("/czlab/taiqi/classify_sensitivity_update/corr1cnbp/",cohort,
  #                       "_0.9_control_11_newbp_update_gene_level_addsamples_corr1cnbp.csv"))){
  #   in.cand<-fread(paste0("/czlab/taiqi/classify_sensitivity_update/corr1cnbp/",cohort,
  #                         "_0.9_control_11_newbp_update_gene_level_addsamples_corr1cnbp.csv"))
  if(file.exists(paste0("/czlab/taiqi/refine_pipline/",cohort,
                        "_0.9_cf_corr_filter_all_potential_escape.csv"))){
    in.cand<-fread(paste0("/czlab/taiqi/refine_pipline/",cohort,
                          "_0.9_cf_corr_filter_all_potential_escape.csv"))
    in.cand$cohort<-cohort
    
    
    anno.seg<-rbind(anno.seg,in.cand,fill=TRUE)
    
  }
}
# biallelic.id<-unique(anno.seg$sample_id[anno.seg$biallelic_expression_x_del_intact|
#                          anno.seg$biallelic_expression_x_flat|
#                          anno.seg$biallelic_expression_x_null])

biallelic.id<-unique(anno.seg$sample_id[anno.seg$FDR_1xi1xa<0.1])
prev.cohort<-""

# all.controls<-anno.seg[anno.seg$control&
#                          !anno.seg$sample_id%in%complex.all.bps$sample_id[
#                            complex.all.bps$breakpoint_phase%in%c("Xi")
#                          ]&
#                          !anno.seg$sample_id%in%anno.seg$sample_id[
#                            anno.seg$FDR_1xi1xa<0.1
#                          ],]
# 
# ## EROSION
# erosion.cases<-anno.seg[!anno.seg$control&
#                           !anno.seg$sample_id%in%complex.all.bps$sample_id[
#                             complex.all.bps$breakpoint_phase%in%c("Xi")
#                           ]&
#                           anno.seg$sample_id%in%anno.seg$sample_id[
#                             anno.seg$FDR_1xi1xa<0.1
#                           ],]

# biallelic.id<-unique(all.controls$sample_id)[sample(length(unique(all.controls$sample_id)),
#                                                     25)]

biallelic.id<-c(#"TCGA-QR-A70U-01A",
                "TCGA-EW-A1P5-01A",
                "TCGA-25-2397-01A","TCGA-24-1555-01A",
                "TCGA-06-0145-01A","TCGA-5B-A90C-01A")

#id<-"TCGA-25-2397-01A"
gene<-TRUE
for(id in unique(biallelic.id)){
  
  print(id)
  
  tmp.samp<-anno.seg[anno.seg$sample_id%in%c(id),]
  cohort<-unique(tmp.samp$cohort)
  
  if(gene){
    sub.samp<-tmp.samp[tmp.samp$FDR_1xi1xa<0.1]
    
    tmp.samp<-merge(sub.samp,gencode[gencode$V3%in%c("gene"),c("start","end","gene_name"),
                                     with=FALSE],
                    by.x=c("gene"),by.y=c("gene_name"))
  }
  
  if(!prev.cohort%in%c(cohort)){
    
    direc.rna<-glue("/czlab/mleventh/TCGA_phase/{cohort}/ASE/")
    
    direc.phase<-paste0("/czlab/mleventh/TCGA_phase/",
                        cohort,"/AD_corrected_read_counts/refilter/")
    
    if(!cohort%in%c("LGG")){
      phase_file<-glue(
        '/czdata/mleventh/TCGA_phase/{cohort}/allelic_counts/refilter/eagle_out/{cohort}_X.vcf.gz')
    }else{
      phase_file<-glue(
        '/czdata/mleventh/TCGA_phase/{cohort}/allelic_counts/eagle_outs/{cohort}_X.vcf.gz')
    }
    
  }

  if(file.exists(paste0("/czlab/mleventh/TCGA_phase/",cohort,
                        "/RNA_correct_phase/RNA_AF/review/recover/",id,
                        "_RNA_rephase.txt"))){
    phased.dat<-fread(paste0("/czlab/mleventh/TCGA_phase/",cohort,
                             "/RNA_correct_phase/RNA_AF/review/recover/",id,
                             "_RNA_rephase.txt"))
    
    #phased.dat<-fread("/czlab/taiqi/refilter_1CNp/OV_TCGA-25-2397-01A_RNA_snps_refilter_uptodate_0728.csv")
    phased.dat$B<-phased.dat$inactive_x
    phased.dat$A<-1-phased.dat$inactive_x
    phased.dat$CONTIG<-phased.dat$contig
    phased.dat$START<-phased.dat$position
    phased.dat$END<-phased.dat$position
    phased.dat$chr<-phased.dat$contig
    phased.dat$start<-phased.dat$START
    phased.dat$end<-phased.dat$END
    
    ## testing
    # looking.genes<-gencode.exon[gencode.exon$start>=100e6&
    #                               #gencode.exon$start<=50e6&
    #                               gencode.exon$chr%in%c("chrX"),
    #                             c("chr","start","end","gene_name")]
    # 
    # test.genes<-unique(gencode[gencode$gene_name%in%
    #                              looking.genes$gene_name&gencode$V3%in%c("gene")&
    #                              !gencode$gene_name%in%c("Y")&
    #                              !gencode$gene_name%in%escape$`Gene name`,
    #                            c("chr","start","end","gene_name")])
    # 
    # test.exon<-determine_anchor_overlap(phased.dat[,c("chr","start","end")],
    #                                     test.genes)
    # phased.dat$test_gene_name<-NA
    # phased.dat$test_gene_name[
    #   test.exon$rep1_idx]<-test.genes$gene_name[test.exon$rep2_idx]
    # phased.rna.testgene<-phased.dat[unique(test.exon$rep1_idx),]
    # 
    # phased.rna.testgene[,mean(B,na.rm=TRUE),by=c("test_gene_name")]
    
    sub.exon<-determine_anchor_overlap(phased.dat[,c("chr","start","end")],
                                       gencode.exon)
    
    phased.dat.exon<-phased.dat[unique(sub.exon$rep1_idx)]
    
    escapee.overlap<-determine_anchor_overlap(phased.dat.exon[,c("chr","start","end")],xist.locus)
    
    phased.x.rna<-phased.dat.exon[which(!seq(1,nrow(phased.dat.exon))%in%
                                             (unique(escapee.overlap$rep1_idx))),]
    
  }else{
    if(file.exists(paste0(direc.rna,id,
                          ".RNA.chrX.hetSNP.AD.txt"))){
      sub.file<-fread(paste0(direc.rna,id,
                             ".RNA.chrX.hetSNP.AD.txt"))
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
               '/czdata/mleventh/TCGA_phase/{cohort}/allelic_counts/refilter/recover/eagle_out/{cohort}_X.vcf.gz'))){
      phase<-fread(glue(
        '/czdata/mleventh/TCGA_phase/{cohort}/allelic_counts/refilter/recover/eagle_out/{cohort}_X.vcf.gz'),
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
    
    
    allelic.x<-allelic.counts[allelic.counts$contig%in%c("chrX"),]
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
    
    phased.dat.x<-phased.dat[phased.dat$chr%in%c("chrX"),]
    overlaps.phase<-determine_anchor_overlap(merge.allele.counts,phased.dat.x)
    
    merge.allele.counts$haplotype<-1
    merge.allele.counts$haplotype[
      overlaps.phase$rep1_idx]<-phased.dat.x$haplotype[overlaps.phase$rep2_idx]
    
    merge.allele.counts$RNA_AF<-merge.allele.counts$allelic_fraction
    merge.allele.counts$RNA_AF[
      merge.allele.counts$haplotype==(-1)]<-1-merge.allele.counts$RNA_AF[
        merge.allele.counts$haplotype==(-1)]
    
    # merge.allele.counts$A<-merge.allele.counts$RNA_AF
    # merge.allele.counts$B<-1-merge.allele.counts$RNA_AF
    
    tmp.table<-data.table(A=merge.allele.counts$RNA_AF,B=1-merge.allele.counts$RNA_AF)
    merge.allele.counts$A<-tmp.table[, do.call(pmax, .SD), .SDcols = c("A", "B")]
    merge.allele.counts$B<-tmp.table[, do.call(pmin, .SD), .SDcols = c("A", "B")]
    
    sub.file.filt<-merge.allele.counts[merge.allele.counts$totalCount>=10&
                                         merge.allele.counts$totalCount_DNA>=10#&
                                       #  merge.allele.counts$position>=2781479&
                                       #   merge.allele.counts$position<=155701383
    ]
    
    sub.exon<-determine_anchor_overlap(sub.file.filt,
                                       gencode.exon)
    
    # sub.file.filt$gene_idx<-NA
    # sub.file.filt$gene_idx[sub.exon$rep1_idx]<-gencode.exon$gene_name[sub.exon$rep2_idx]
    # 
    # sub.file.filt[,"A_gene":=median(A,na.rm=TRUE),by=c("gene_idx")]
    # sub.file.filt[,"B_gene":=median(B,na.rm=TRUE),by=c("gene_idx")]
    # sub.file.filt[,"midpoint":=(max(position,na.rm=TRUE)+min(
    #   position,na.rm=TRUE))/2,by=c("gene_idx")]
    
    sub.file.exon<-sub.file.filt[unique(sub.exon$rep1_idx),]
    
    
    ## get median of each overlapping gene and use teh median position
    
    escapee.overlap<-determine_anchor_overlap(sub.file.exon,xist.locus)
    
    sub.file.exon.noe<-sub.file.exon[which(!seq(1,nrow(sub.file.exon))%in%
                                             (unique(escapee.overlap$rep1_idx))),]
    
    ### find and correct putative flips after first 20 megabases
    phased.x.rna<-sub.file.exon.noe[sub.file.exon.noe$position>2781479&
                               sub.file.exon.noe$position<155701383#&
                                 #!duplicated(sub.file.exon.noe$gene_idx)#&
                             # (sub.file.exon.noe$position<xist.locus$start|
                             #   sub.file.exon.noe$position>xist.locus$end)#&
                             #(sub.file.exon$A>=0.8|
                             #sub.file.exon$A<=0.2)
    ]
    
    phased.x.rna$CONTIG<-phased.x.rna$contig
    phased.x.rna$START<-phased.x.rna$position
    phased.x.rna$END<-phased.x.rna$position
    
    # phased.x.rna$START<-phased.x.rna$midpoint
    # phased.x.rna$END<-phased.x.rna$midpoint
  }

  
  cytobands<-fread("/czdata/References/GRCh38/gBands.hg38.head.txt")
  cytobands.sub<-cytobands[cytobands$chr%in%c("chrX")]
  cytobands.sub$start_mb<-cytobands.sub$start/1e6
  cytobands.sub$end_mb<-cytobands.sub$end/1e6
  
  if(!c("Start")%in%colnames(tmp.samp)){
    tmp.samp$Start<-tmp.samp$start
    tmp.samp$End<-tmp.samp$end
  }
  
  ## bring in the DNA and rearrangement data
  if(!prev.cohort%in%c(cohort)){
    if(cohort%in%c("OV_inocras","UCEC","UCS","CESC","OV")){
      seg.assign<-fread(glue(
        "/czlab/mleventh/TCGA_phase/{cohort}/RNA_correct_phase/review/recover/CN_Xi_Xa_annotated_segments.txt"))
    }else{
      # seg.assign<-fread(glue(
      #   "/czlab/mleventh/TCGA_phase/{cohort}/RNA_correct_phase/CN_Xi_Xa_annotated_segments_male.txt"))
      if(file.exists(glue(
        "/czlab/mleventh/TCGA_phase/{cohort}/RNA_correct_phase/review/recover/CN_Xi_Xa_annotated_segments_withmale_phase.txt"))){
        
        
        seg.assign<-fread(glue(
          "/czlab/mleventh/TCGA_phase/{cohort}/RNA_correct_phase/review/recover/CN_Xi_Xa_annotated_segments_withmale_phase.txt"))
      }else{
        next
      }
    }
  }
  cn.seg.x<-seg.assign[seg.assign$Chromosome%in%c("X","chrX")&
                         seg.assign$sample_id%in%c(id),]
  
  bkpt.format<-fread('/czlab/mleventh/TCGA_phase/X_chrom_deseq/TCGA_breakpoints/august_update/TCGA_CN_verified_breakpoints_rescue_stricter_bp_strandinfo.txt')
  #interest.sample<-c("TCGA-2G-AAF0-01A")
  
  bkpt.interest<-bkpt.format[bkpt.format$sample_id%in%c(id),]
  
  colnames(bkpt.interest)[c(1,2,7,8,9)]<-c("chr","pos","str",
                                           "chr_rearrange","pos_rearrange")
  
  x.breaks<-bkpt.interest[bkpt.interest$chr%in%c("X"),
                          c("chr","pos","str","chr_rearrange",
                            "pos_rearrange","breakpoint_type","breakpoint_phase")]
  x.breaks<-x.breaks[order(x.breaks$pos)]
  
  if(file.exists(paste0("/czlab/mleventh/TCGA_phase/",cohort,
                        "/RNA_correct_phase/DNA_CN/review/recover/",id,
                        "_RNA_phase.txt"))){
    phased.dat<-fread(paste0("/czlab/mleventh/TCGA_phase/",cohort,
                             "/RNA_correct_phase/DNA_CN/review/recover/",id,
                             "_RNA_phase.txt"))
    phased.dat$CONTIG<-phased.dat$chr
    phased.dat$START<-phased.dat$start
    phased.dat$END<-phased.dat$end
  }else{
    phased.dat<-fread(paste0(
      "/czlab/mleventh/TCGA_phase/",cohort,
      "/AD_corrected_read_counts/refilter/",id,
      "_AD_corrected_read_counts.txt"))
  }
  
  phased.x<-phased.dat[phased.dat$CONTIG%in%c("chrX","X"),]
  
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
  
  if(all(cn.seg.x$active_x%in%c("A"))){
    phased.x$Xa<-phased.x$A_100kb
    phased.x$Xi<-phased.x$B_100kb
  }else if(all(cn.seg.x$active_x%in%c("B"))){
    phased.x$Xa<-phased.x$B_100kb
    phased.x$Xi<-phased.x$A_100kb
  }else{
    next
  }
  
  if(all(cn.seg.x$active_x%in%c("A"))){
    phased.x.rna$Xa<-phased.x.rna$A
    phased.x.rna$Xi<-phased.x.rna$B
  }else if(all(cn.seg.x$active_x%in%c("B"))){
    phased.x.rna$Xa<-phased.x.rna$A
    phased.x.rna$Xi<-phased.x.rna$B
  }else{
    next
  }
  
  # if(all(cn.seg.x$active_x%in%c("A"))){
  #   phased.x.rna$Xa<-phased.x.rna$A_gene
  #   phased.x.rna$Xi<-phased.x.rna$B_gene
  # }else if(all(cn.seg.x$active_x%in%c("B"))){
  #   phased.x.rna$Xa<-phased.x.rna$A_gene
  #   phased.x.rna$Xi<-phased.x.rna$B_gene
  # }else{
  #   next
  # }
  
  cytobands<-fread("/czdata/References/GRCh38/gBands.hg38.head.txt")
  cytobands.sub<-cytobands[cytobands$chr%in%c("chrX")]
  cytobands.sub$start_mb<-cytobands.sub$start/1e6
  cytobands.sub$end_mb<-cytobands.sub$end/1e6
  
  prev.cohort<-cohort
  
  tmp.samp$plot_position<-((tmp.samp$start+tmp.samp$end)/2)/10e5
  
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
    geom_text(data=tmp.samp,
              aes(x = as.numeric(plot_position), y = 1, label = gene, angle = 45),
              hjust = 0,
              vjust = -1,
              size = 6/.pt
    ) +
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
          strip.background = element_blank(),
          plot.margin = margin(t = 0, r = 0, b = 0, l = 0, "pt"))+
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
          axis.ticks=element_blank(),
          plot.margin = margin(t = 0, r = 0, b = 0, l = 0, "pt"))+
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
    # geom_text(data=tmp.samp,
    #           aes(x = as.numeric(plot_position), y = 1, label = gene, angle = 45), 
    #           hjust = 0, 
    #           vjust = -1, 
    #           size = 6/.pt
    # ) +
    geom_rect(data=tmp.samp,aes(xmin = Start_gene/1e6, xmax = End_gene/1e6, 
                                #xmin = c(0,40,90), xmax = c(10,50,100),
                                ymin = 0, ymax = 1), 
              fill = "#ff7f0e", 
              alpha = 0.2, 
              color = "#ff7f0e")+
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
  
  
  # ggsave(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/chromothripsis_review/RNA/bygene/cz_reviz/",
  #               id,"_RNA_biallelic.pdf"),width=1.9966,height=2.7491)
  # ggsave(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/chromothripsis_review/RNA/bygene/cz_reviz/",
  #               id,"_RNA_biallelic.png"),width=1.9966,height=2.7491)
  
  # ggsave(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/chromothripsis_review/RNA/bygene/cz_reviz/",
  #               id,"_RNA_biallelic_wide.pdf"),width=2.7104,height=1.3049)
  # ggsave(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/chromothripsis_review/RNA/bygene/cz_reviz/",
  #               id,"_RNA_biallelic_wide.png"),width=2.7104,height=1.3049)
  
  # ggsave(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/chromothripsis_review/RNA/bygene/cz_reviz/",
  #               id,"_RNA_biallelic_wide.pdf"),width=3.395833,height=2.833333)
  # ggsave(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/chromothripsis_review/RNA/bygene/cz_reviz/",
  #               id,"_RNA_biallelic_wide.png"),width=3.395833,height=2.833333)
  
  ggsave(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/chromothripsis_review/RNA/bygene/cz_reviz/",
                id,"_RNA_biallelic_wide_solvex_patch.pdf"),width=3.395833,height=2.833333)
  ggsave(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/chromothripsis_review/RNA/bygene/cz_reviz/",
                id,"_RNA_biallelic_wide_solvex_patch.png"),width=3.395833,height=2.833333)
 
  # (p5/p3) + plot_layout(heights = c(1.5,0.05))
  
  p1<-ggplot(phased.x)+geom_point(aes(
    x=START/10e5,y=Xa),color="black",size=0.1)+
    geom_point(aes(
      x=START/10e5,y=Xi),color="gray",size=0.1)+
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
                       breaks = c("Xa","Xi"),
                       values = c("black","grey"))+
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
  
  (p1/p6/p3) + plot_layout(heights = c(2,1,0.1))& 
    theme(plot.margin = unit(c(1, 1, 1, 1), "pt"))
  
  ggsave(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/chromothripsis_review/RNA/bygene/cz_reviz/",
                id,"_DNA_RNA_biallelic.pdf"),width=2.7104,height=1.3049)
  ggsave(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/chromothripsis_review/RNA/bygene/cz_reviz/",
                id,"_RNA_biallelic.png"),width=2.7104,height=1.3049)
  
}
