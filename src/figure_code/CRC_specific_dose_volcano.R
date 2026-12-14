library(data.table)
library(ggplot2)
library(ggrepel)
library(DESeq2)
library(ComplexHeatmap)
library(glue)

determine_anchor_overlap <- function(rep1_anchor, rep2_anchor, max_gap = -1L) {
  rep1_ranges <- GenomicRanges::makeGRangesFromDataFrame(rep1_anchor)
  rep2_ranges <- GenomicRanges::makeGRangesFromDataFrame(rep2_anchor)
  
  # adjust seq levels
  chr.sizes<-fread("/czdata/References/GRCh38/ChrArms.txt")
  chr.sizes$chrom<-gsub("chr|p|q","",chr.sizes$label)
  
  megabase.bins<-data.table()
  for(chr in unique(chr.sizes$chrom)){
    bin.df<-data.table(chr=chr,start=seq(1,max(chr.sizes$right[
      chr.sizes$chrom%in%c(chr)])-1e6,
      by=1e6),
      end=seq(1e6,max(chr.sizes$right[chr.sizes$chrom%in%c(chr)]),
              by=1e6))
    megabase.bins<-rbind(megabase.bins,bin.df)
  }
  
  auto.counts<-megabase.bins[!megabase.bins$chr%in%c("X","Y")]
  auto.counts$count<-0
  
  if(cohort%in%c("UCEC","OV","UCS","CESC")){
    seg.assign<-fread(glue(
      "/czlab/mleventh/TCGA_phase/{cohort}/RNA_correct_phase/review/recover/CN_Xi_Xa_annotated_segments.txt"))
  }else{
    seg.assign<-fread(glue(
      "/czlab/mleventh/TCGA_phase/{cohort}/RNA_correct_phase/review/recover/CN_Xi_Xa_annotated_segments_withmale_phase.txt"))
  }
  
  ov.pur.ploid<-fread(glue("/czdata/mleventh/TCGA_terra_metadata/abs_review/{cohort}_review.tsv"))
  
  if(c("abs2_manual_review_ploidy")%in%colnames(ov.pur.ploid)){
    ov.pur.ploid$abs2_ploidy_WGS<-as.numeric(ov.pur.ploid$abs2_manual_review_ploidy)
    ov.pur.ploid$abs2_purity_WGS<-as.numeric(ov.pur.ploid$abs2_manual_review_purity)
  }
  ov.pur.ploid<-ov.pur.ploid[!duplicated(ov.pur.ploid$tumor_submitter_id)]
  
  # seg.assign.ploid<-merge(seg.assign,ov.pur.ploid[,c(
  #   "tumor_submitter_id","abs2_ploidy_WGS"),with=FALSE],
  #                         by.x=c("sample_id"),by.y=c("tumor_submitter_id"))
  
  loh.segs<-seg.assign[(round(seg.assign$A_corr)>0&round(seg.assign$B_corr)==0)|
                         (round(seg.assign$B_corr)>0&round(seg.assign$A_corr)==0)]
  overlap.dat<-as.data.table(determine_anchor_overlap(auto.counts,loh.segs))
  
  site.count<-overlap.dat[,.N,by=c("rep1_idx")]
  
  auto.counts$count[site.count$rep1_idx]<-site.count$N
  auto.counts$perc<-auto.counts$count/length(unique(seg.assign$sample_id))
  
  auto.counts$cohort<-cohort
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

hypergeom_test<-function(x,m,n,k){
  # x: number of successes
  # m: number of successes in population
  # n: size of population
  # k: number of draws
  return(1-phyper(x-1,m,n-m,k))
}

deseq.res<-fread("/czlab/mleventh/TCGA_phase/X_chrom_deseq/nomol/november_freeze//shrink_LFC_results__Xa_CN_covar_absolute_aneu_sex_CRC_flat.txt")

gencode<-fread("/czdata/References/GRCh38/gencode/gencode.v25.annotation.gtf")

colnames(gencode)[c(1,4,5)]<-c("chr","start","end")

gencode$gene_name<-gsub(
  'gene_name \\\"|\\"',"",
  stringr::str_extract(gencode$V9,
                       'gene_name \\"[0-9A-Za-z-\\.]+'))

gencode$gene_type<-gsub(
  'gene_type \\\"|\\"',"",
  stringr::str_extract(gencode$V9,
                       'gene_type \\"[0-9A-Za-z-\\._]+'))

deseq.res$group<-""
deseq.res$group[deseq.res$padj<0.1&deseq.res$log2FoldChange>0&
                  deseq.res$hgnc_symbol%in%gencode$gene_name[
                    gencode$chr%in%c("chrX")]]<-"Upregulated\nX"
deseq.res$group[deseq.res$padj<0.1&deseq.res$log2FoldChange<0&
                  deseq.res$hgnc_symbol%in%gencode$gene_name[
                    !gencode$chr%in%c("chrX")]]<-"Downregulated\nautosome"

deseq.res.sub<-deseq.res[deseq.res$hgnc_symbol%in%gencode$gene_name[gencode$gene_type%in%c("protein_coding")]|
                           deseq.res$hgnc_symbol%in%c("XIST","TSIX")]
ggplot(data=deseq.res.sub, aes(y=-log10(padj),
                             x=log2FoldChange,
                           color=group
                             #color=label
)) +
  #geom_point(stat="identity",alpha=0.1)+
  ggrastr::geom_point_rast(alpha=0.1,dpi=300)+
  #geom_point() +
  scale_color_manual("Gene type",
                                        breaks = c("N/A","Upregulated\nX",
                                                   "Downregulated\nautosome"),
                                        values = c("black", "red","blue"))+
  geom_hline(aes(yintercept=(-log10(0.1))), colour="black", linetype="dashed")+
  # geom_vline(aes(xintercept=1), colour="black", linetype="dashed")+
  # geom_vline(aes(xintercept=-1), colour="black", linetype="dashed")+
  theme_classic()+
  geom_text_repel(data=deseq.res.sub[deseq.res.sub$group!=""],aes(label=hgnc_symbol),
                  size=6/.pt,max.overlaps=20)+
  scale_x_continuous(n.breaks = 5, limits = c(-2.5, 2.5))+
  #theme(legend.position = "none")+
  theme(axis.text=element_text(size=6,color="black"),
        axis.title=element_text(size=6,color="black"),
        legend.title=element_text(size=6,color="black"),
        legend.text=element_text(size=6,color="black"))+
  xlab(paste0('log2 fold change per Xa copy'))+
  ylab('negative log10 FDR-adjusted p-value')
ggsave("/czlab/mleventh/TCGA_phase/X_chrom_deseq/nomol/november_freeze//volcano_reformatted_CRC_MSS.pdf",
       width=4.6936,height=2.635417)
ggsave("/czlab/mleventh/TCGA_phase/X_chrom_deseq/nomol/november_freeze/volcano_reformatted_CRC_MSS.png",
       width=4.6936,height=2.635417)

## upload hallmark once
hallmark_token <- gprofiler2::upload_GMT_file(gmtfile = "ref/MSigDB_Hallmark_2020.gmt")
gostres <- gprofiler2::gost(query = deseq.res.sub$hgnc_symbol[deseq.res.sub$group%in%c("Upregulated\nX")],
                     #organism = "hsapiens", 
                     organism = "gp__J36E_jSEW_QXk",
                     ordered_query = FALSE,
                     multi_query = FALSE, significant = TRUE, exclude_iea = FALSE,
                     measure_underrepresentation = FALSE, evcodes = TRUE,
                     user_threshold = 0.05,correction="g_SCS",
                     domain_scope = "annotated",
                     numeric_ns = "", as_short_link = FALSE)

res<-gostres$result

res.sub<-res[res$source%in%c("GO:BP","GO:MF","REAC")&res$intersection_size>=3&
               res$term_size<1000,]

## check with dependencies in CRC??
traj.df<-fread(paste0("CCLE_dat/sig_dependencies/CRISPR/X_phased/gistic/CRC_Xa_9958001_11801797_sig_cohort_retest.txt"))
traj.df$difference<-traj.df$mut_avg-traj.df$wt_avg

traj.sig<-traj.df[
  !is.na(traj.df$qval)]
traj.sig<-traj.sig[order(traj.sig$difference)]

ranks<-traj.sig$difference

ranks[is.infinite(ranks)]<-.Machine$double.xmax
names(ranks)<-traj.sig$geneID
ranks<-ranks[!duplicated(names(ranks))]
ranks<-ranks[!is.na(names(ranks))]

pathways<-fgsea::gmtPathways("ref/MSigDB_Hallmark_2020.txt")
names(pathways)<-gsub(" R-HSA-[0-9]+","",names(pathways))
names(pathways)<-gsub(" \\(GO:[0-9]+\\)","",names(pathways))

set.seed(42)
fgseaRes <- fgsea::fgsea(pathways, ranks,nproc=1,
                  minSize=5,maxSize=500)


fgsea.sig<-fgseaRes[fgseaRes$padj<0.1,]

## Make MA plot
ggplot(data=deseq.res.sub, aes(x=baseMean,
                               y=log2FoldChange,
                               color=group
                               #color=label
)) +
  #geom_point(stat="identity",alpha=0.1)+
  ggrastr::geom_point_rast(alpha=0.1,dpi=300)+
  #geom_point() +
  scale_color_manual("Gene type",
                     breaks = c("N/A","Upregulated X",
                                "Downregulated autosome"),
                     values = c("black", "red","blue"))+
  #geom_hline(aes(yintercept=(-log10(0.1))), colour="black", linetype="dashed")+
  # geom_vline(aes(xintercept=1), colour="black", linetype="dashed")+
  # geom_vline(aes(xintercept=-1), colour="black", linetype="dashed")+
  theme_classic()+
  geom_text_repel(data=deseq.res.sub[deseq.res.sub$group!=""],aes(label=hgnc_symbol),
                  size=6/.pt,max.overlaps=40)+
  scale_y_continuous(n.breaks = 5, limits = c(-2.5, 2.5))+
  #theme(legend.position = "none")+
  theme(axis.text=element_text(size=6,color="black"),
        axis.title=element_text(size=6,color="black"),
        legend.title=element_text(size=6,color="black"),
        legend.text=element_text(size=6,color="black"))+
  ylab(paste0('log2 fold change per Xa copy'))+
  xlab('mean of counts')
ggsave("/czlab/mleventh/TCGA_phase/X_chrom_deseq/nomol/MAplot_CRC_MSS.pdf",
       width=3.104167,height=1.479167)
ggsave("/czlab/mleventh/TCGA_phase/X_chrom_deseq/nomol/MAplot_CRC_MSS.png",
       width=3.104167,height=1.479167)

## show overlap of DNA repair
pathway.crc<-fread("/czlab/mleventh/TCGA_phase/X_chrom_deseq/nomol/CRC_xa_gain_enriched_pathways_sorted_aneu_sex_flat.txt")

pathways.sig<-pathway.crc[pathway.crc$padj<0.1,]

## show expression of oncogenes?
andylist<-fread("CGC_ref/Oncogene_list_cancerGeneList.tsv")
andy.onco<-andylist[andylist$`Core Cancer Gene`==1&
                      #andylist$`Hugo Symbol`%in%gencode$gene_name[gencode$chr%in%c("chrX")]&
                      andylist$`Gene Type`%in%c("ONCOGENE")]
andy.tsg<-andylist[andylist$`Core Cancer Gene`==1&
                      #andylist$`Hugo Symbol`%in%gencode$gene_name[gencode$chr%in%c("chrX")]&
                      andylist$`Gene Type`%in%c("TSG")]

## show CLDN18 expression
xa.deseq<-readRDS(paste0(
  "/czlab/mleventh/TCGA_phase/X_chrom_deseq/nomol/CRC_Xa_copies_sex_aneu_flat.rds"))

## show overlap of DNA repair, ovarian
pathway.crc<-fread("/czlab/mleventh/TCGA_phase/X_chrom_deseq/nomol/OV_xi_gain_enriched_pathways_sorted_aneu_sex_flat.txt")

pathways.sig<-pathway.crc[pathway.crc$padj<0.1,]

## repeat for Ovarian cancer xi loss
deseq.res<-fread("/czlab/mleventh/TCGA_phase/X_chrom_deseq/nomol/november_freeze/shrink_LFC_results__Xi_CN_covar_absolute_aneu_sex_OV_flat.txt")

andylist<-fread("CGC_ref/Oncogene_list_cancerGeneList.tsv")

ov.x.tsgs<-andylist[#(andylist$OV_Andy|andylist$OV_PanCan)&
                      grepl("X",andylist$`Chr Band`)&
                      andylist$`Role in Cancer CGC`%in%c("TSG","TSG, fusion")]

deseq.res$group<-""
deseq.res$group[deseq.res$padj<0.1&deseq.res$log2FoldChange>0&
                  deseq.res$hgnc_symbol%in%gencode$gene_name[
                    gencode$chr%in%c("chrX")]]<-"Upregulated X"
deseq.res$group[deseq.res$padj<0.1&deseq.res$log2FoldChange<0&
                  deseq.res$hgnc_symbol%in%gencode$gene_name[
                    gencode$chr%in%c("chrX")]]<-"Downregulated X"
deseq.res$group[deseq.res$padj<0.1&deseq.res$log2FoldChange<0&
                  deseq.res$hgnc_symbol%in%gencode$gene_name[
                    !gencode$chr%in%c("chrX")]]<-"Downregulated autosome"
deseq.res$group[deseq.res$padj<0.1&deseq.res$log2FoldChange>0&
                  deseq.res$hgnc_symbol%in%gencode$gene_name[
                    !gencode$chr%in%c("chrX")]]<-"Upregulated autosome"

deseq.res.sub<-deseq.res[(deseq.res$hgnc_symbol%in%gencode$gene_name[gencode$gene_type%in%c("protein_coding")#&
                                                                      #gencode$chr%in%c("chrX")
                                                                      ]|
                           deseq.res$hgnc_symbol%in%c("XIST","TSIX"))]
ggplot(data=deseq.res.sub, aes(y=-log10(padj),
                               x=log2FoldChange,
                               color=group
                               #color=label
)) +
  #geom_point(stat="identity",alpha=0.1)+
  ggrastr::geom_point_rast(alpha=0.1,dpi=300)+
  #geom_point() +
  scale_color_manual("Gene type",
                     breaks = c("N/A","Upregulated X",
                                "Downregulated X","Upregulated autosome",
                                "Downregulated autosome"),
                     values = c("black", "#ff7f0e","#1f77b4",
                                "#d62728","#9467bd"))+
  geom_hline(aes(yintercept=(-log10(0.1))), colour="black", linetype="dashed")+
  # geom_vline(aes(xintercept=1), colour="black", linetype="dashed")+
  # geom_vline(aes(xintercept=-1), colour="black", linetype="dashed")+
  theme_classic()+
  geom_text_repel(data=deseq.res.sub[deseq.res.sub$group!=""],aes(label=hgnc_symbol),
                  size=6/.pt,max.overlaps=40)+
  scale_x_continuous(n.breaks = 5, limits = c(-2.5, 2.5))+
  #theme(legend.position = "none")+
  theme(axis.text=element_text(size=6,color="black"),
        axis.title=element_text(size=6,color="black"),
        legend.title=element_text(size=6,color="black",margin=margin(0,0,0,0)),
        legend.text=element_text(size=6,color="black",margin=margin(0,0,0,-5)),
        legend.margin = margin(t = 0, r = 0, b = 0, l = 0),
        legend.box.margin = margin(t = -10, r = 0, b = -10, l = -10),
        legend.spacing.y = unit(0.001, "mm"),
        legend.spacing.x = unit(0.01, "mm"))+
  guides(fill = guide_legend(byrow = TRUE))+
  xlab(paste0('log2 fold change per Xi copy'))+
  ylab('negative log10 FDR-adjusted p-value')
ggsave("/czlab/mleventh/TCGA_phase/X_chrom_deseq/nomol/november_freeze/OV_Xi_volcano_squeesh.pdf",
       width=4.229167,height=1.260417)
ggsave("/czlab/mleventh/TCGA_phase/X_chrom_deseq/nomol/november_freeze/OV_Xi_volcano_squeesh.png",
       width=4.229167,height=1.260417)

ggplot(data=deseq.res.sub, aes(x=baseMean,
                               y=log2FoldChange,
                               color=group
                               #color=label
)) +
  #geom_point(stat="identity",alpha=0.1)+
  ggrastr::geom_point_rast(alpha=0.1,dpi=300)+
  #geom_point() +
  scale_color_manual("Gene type",
                     breaks = c("N/A","Correlated with Xi CN",
                                "Anticorrelated with Xi CN"),
                     values = c("black", "red","blue"))+
  #geom_hline(aes(yintercept=(-log10(0.1))), colour="black", linetype="dashed")+
  # geom_vline(aes(xintercept=1), colour="black", linetype="dashed")+
  # geom_vline(aes(xintercept=-1), colour="black", linetype="dashed")+
  theme_classic()+
  geom_text_repel(data=deseq.res.sub[deseq.res.sub$group!=""],aes(label=hgnc_symbol),
                  size=6/.pt,max.overlaps=40)+
  scale_y_continuous(n.breaks = 5, limits = c(-2.5, 2.5))+
  #theme(legend.position = "none")+
  theme(axis.text=element_text(size=6,color="black"),
        axis.title=element_text(size=6,color="black"),
        legend.title=element_text(size=6,color="black"),
        legend.text=element_text(size=6,color="black"))+
  ylab(paste0('log2 fold change per Xa copy'))+
  xlab('mean of counts')

## just plot the counts of the individual tumor suppresors ya dink
dds<-readRDS("/czlab/mleventh/TCGA_phase/X_chrom_deseq/nomol/OV_Xi_copies_sex_aneu_flat.rds")

deseq.res<-fread("/czlab/mleventh/TCGA_phase/X_chrom_deseq/nomol/shrink_LFC_results__Xi_CN_covar_absolute_aneu_sex_OV_flat.txt")

andylist.driv<-fread("CGC_ref/merged_driver_table.tsv")
andylist<-fread("CGC_ref/Oncogene_list_cancerGeneList.tsv")
oncogene<-andylist[andylist$`Gene Type`%in%c("TSG")&
                     andylist$`Core Cancer Gene`==1]

# ov.x.tsgs<-andylist[#(andylist$OV_Andy|andylist$OV_PanCan)&
#   grepl("X",andylist$`Chr Band`)&
#     andylist$`Role in Cancer CGC`%in%c("TSG","TSG, fusion")]

ov.x.tsgs<-andylist[andylist$`Gene Type`%in%c("TSG","ONCOGENE_AND_TSG")&
                      andylist$`Core Cancer Gene`==1&
                      andylist$`Hugo Symbol`%in%gencode$gene_name[
                        gencode$chr%in%c("chrX")]]

sig.res<-deseq.res[deseq.res$padj<0.1&deseq.res$hgnc_symbol%in%ov.x.tsgs$`Hugo Symbol`,]

gene.idx<-which(deseq.res$hgnc_symbol%in%sig.res$hgnc_symbol)
sub.genes<-deseq.res$hgnc_symbol[gene.idx]

total.count.dat<-data.table()
for(i in 1:length(gene.idx)){
  d <- plotCounts(dds, gene=gene.idx[i], intgroup="Xi_copies", 
                  returnData=TRUE)
  d$gene<-sub.genes[i]
  
  total.count.dat<-rbind(total.count.dat,d)
}
library("ggplot2")
total.count.dat$copy_factor<-factor(total.count.dat$Xi_copies)
ggplot(total.count.dat[total.count.dat$Xi_copies%in%c("0","1")],
       aes(y=as.numeric(count), x=copy_factor)) + 
  geom_violin()+
  geom_boxplot(width=0.25, alpha=0) +
  # geom_point(position=position_jitter(width=0.01)
  # )+
  facet_wrap(~gene,scale="free_y")+
  theme_classic()+
  theme(axis.text=element_text(size=6,color="black"),
        axis.title=element_text(size=6,color="black"),
        legend.title=element_text(size=6,color="black"),
        legend.text=element_text(size=6,color="black"),
        strip.text=element_text(size=6,color="black"),
        strip.background = element_blank())+
  xlab('Number of Xi copies')+
  ylab('RNA counts')
ggsave("/czlab/mleventh/TCGA_phase/X_chrom_deseq/plots/X_TSG_ov_all_even_thinner_ratio_now_taller.pdf",
       width=4.229167,height=2.289)
ggsave("/czlab/mleventh/TCGA_phase/X_chrom_deseq/plots/X_TSG_ov_all_even_thinner_ratio_now_taller.png",
       width=4.229167,height=2.289)

## then plot mutual exclusivity of losses on Xi, gains of Xa, and mutations in those genes

cohort.list<-c("OV")

arm.dist<-data.table()
ov.pur.ploid<-data.table()
for(cohort in cohort.list){
  
  ov.pur.ploid.tmp<-fread(glue("/czdata/mleventh/TCGA_terra_metadata/abs_review/{cohort}_review.tsv"))
  ov.pur.ploid.tmp$cohort<-cohort
  if(c("abs2_manual_review_ploidy")%in%colnames(ov.pur.ploid.tmp)){
    ov.pur.ploid.tmp$abs2_ploidy_WGS<-as.numeric(ov.pur.ploid.tmp$abs2_manual_review_ploidy)
    ov.pur.ploid.tmp$abs2_purity_WGS<-as.numeric(ov.pur.ploid.tmp$abs2_manual_review_purity)
  }
  ov.pur.ploid.tmp<-ov.pur.ploid.tmp[!duplicated(ov.pur.ploid.tmp$tumor_submitter_id)]
  ov.pur.ploid<-rbind(ov.pur.ploid,ov.pur.ploid.tmp,fill=TRUE)
  
  
  if(file.exists(paste0("/czlab/mleventh/TCGA_phase/",cohort,
                        "/AS_CN_analyze/review/recover/median_CN_by_sample_chr_armfemale.txt"))){
    female.arm<-fread(paste0("/czlab/mleventh/TCGA_phase/",cohort,
                             "/AS_CN_analyze/review/recover/median_CN_by_sample_chr_armfemale.txt"))
    female.arm$cohort<-cohort
  }else{
    female.arm<-data.table()
  }
  
  if(file.exists(paste0("/czlab/mleventh/TCGA_phase/",cohort,
                        "/AS_CN_analyze/review/recover/median_CN_by_sample_chr_armmale.txt"))){
    male.arm<-fread(paste0("/czlab/mleventh/TCGA_phase/",cohort,
                           "/AS_CN_analyze/review/recover/median_CN_by_sample_chr_armmale.txt"))
    male.arm$cohort<-cohort
  }else{
    male.arm<-data.table()
  }
  
  arm.dist<-rbind(arm.dist,male.arm,female.arm)
}

arm.dist.nocent<-arm.dist[!arm.dist$chr_arm%in%c("13p","14p","15p",
                                                 "21p","22p","PAR1","PAR2"
),]

# par.arms<-fread("/czlab/mleventh/TCGA_phase/X_chrom_deseq/median_PAR_by_sample_chr_arm_female.txt")
# par.arms<-merge(par.arms,ov.pur.ploid[,c("tumor_submitter_id","cohort")],
#                 by.x="sample_id",by.y="tumor_submitter_id")
# 
# arm.dist.nocent<-rbind(arm.dist.nocent,par.arms)

dat.mat.a<-tidyr::pivot_wider(arm.dist.nocent[
  arm.dist.nocent$haplotype%in%c("A")&
    !grepl("X",arm.dist.nocent$chr_arm)],
  names_from = chr_arm,values_from = haplotype_mean)

dat.mat.b<-tidyr::pivot_wider(arm.dist.nocent[
  arm.dist.nocent$haplotype%in%c("B")&
    !grepl("X",arm.dist.nocent$chr_arm)],
  names_from = chr_arm, values_from = haplotype_mean)

min.mat<-pmin(data.matrix(dat.mat.a[,4:(ncol(dat.mat.a)-2)]),
              data.matrix(dat.mat.b[,4:(ncol(dat.mat.a)-2)]))
max.mat<-pmax(data.matrix(dat.mat.a[,4:(ncol(dat.mat.a)-2)]),
              data.matrix(dat.mat.b[,4:(ncol(dat.mat.a)-2)]))

dat.mat.a[,4:(ncol(dat.mat.a)-2)]<-max.mat
dat.mat.b[,4:(ncol(dat.mat.b)-2)]<-min.mat

dat.mat.X<-tidyr::pivot_wider(arm.dist.nocent[
  arm.dist.nocent$haplotype%in%c("A")&
    grepl("X",arm.dist.nocent$chr_arm)],
  names_from = chr_arm, values_from = haplotype_mean)

dat.mat.a<-dat.mat.a[dat.mat.a$sample_id%in%dat.mat.X$sample_id,]
dat.mat.b<-dat.mat.b[dat.mat.b$sample_id%in%dat.mat.X$sample_id,]

auto.medians<-matrixStats::rowMedians(data.matrix(cbind(dat.mat.a[,4:(ncol(dat.mat.a)-2)],
                                                        dat.mat.b[,4:(ncol(dat.mat.b)-2)])),na.rm=TRUE)
auto.medians.all<-matrixStats::rowMedians(data.matrix(dat.mat.a[,4:(ncol(dat.mat.a)-2)]+
                                                        dat.mat.b[,4:(ncol(dat.mat.b)-2)]),na.rm=TRUE)

# ov.pur.ploid<-fread(glue(
#   "/czdata/mleventh/TCGA_terra_metadata/{cohort}_absolute.tsv"))
participants<-dir("TCGA_terra_metadata/",pattern="participant.tsv")
participant.tables<-data.table()

for(i in 1:length(participants)){
  tmp.part<-fread(paste0("TCGA_terra_metadata/",participants[i]))
  participant.tables<-rbind(tmp.part,participant.tables,
                            fill=TRUE)
}

sex.rows<-rep("female",nrow(dat.mat.a))
sex.rows[gsub("-[0-9A-Z]+$","",dat.mat.a$sample_id)%in%
           participant.tables$submitter_id[
             participant.tables$gender%in%c("male")]]<-"male"

## repeat, plotting only female
dat.mat.a.fem<-dat.mat.a[gsub("-[0-9A-Z]+$","",dat.mat.a$sample_id)%in%
                           participant.tables$submitter_id[
                             participant.tables$gender%in%c("female")],]

female.count<-as.data.table(dat.mat.a.fem)[,.N,by=c("cohort")]

autosome.order<-c("1p","1q","2p","2q","3p","3q","4p","4q","5p","5q",
                  "6p","6q","7p","7q","8p","8q","9p","9q",
                  "10p","10q","11p","11q","12p","12q","13q","14q","15q",
                  "16p","16q","17p","17q","18p","18q","19p","19q",
                  "20p","20q","21q","22q")
## hierarchcically cluster by X chromosome
auto.medians<-matrixStats::rowMedians(data.matrix(cbind(dat.mat.a.fem[,4:(ncol(dat.mat.a)-2)],
                                                        dat.mat.b[dat.mat.b$sample_id%in%
                                                                    dat.mat.a.fem$sample_id,4:(ncol(dat.mat.b)-2)])),na.rm=TRUE)
auto.medians.combine<-matrixStats::rowMedians(data.matrix(dat.mat.a.fem[,4:(ncol(dat.mat.a)-2)]+
                                                            dat.mat.b[dat.mat.b$sample_id%in%
                                                                        dat.mat.a.fem$sample_id,4:(ncol(dat.mat.b)-2)]),na.rm=TRUE)
auto.stdev<-apply(data.matrix(dat.mat.a.fem[,4:(ncol(dat.mat.a)-2)]+
                                dat.mat.b[dat.mat.b$sample_id%in%
                                            dat.mat.a.fem$sample_id,4:(ncol(dat.mat.b)-2)]),1,stats::mad,
                  na.rm=TRUE)
auto.hap.stdev<-apply(data.matrix(cbind(dat.mat.a.fem[,4:(ncol(dat.mat.a)-2)],
                                        dat.mat.b[dat.mat.b$sample_id%in%
                                                    dat.mat.a.fem$sample_id,4:(ncol(dat.mat.b)-2)])),1,stats::mad,
                      na.rm=TRUE)

## bring in the allele fractions
in.mat.a<-fread(glue("/czlab/mleventh/TCGA_phase/{cohort}/AS_CN_analyze/review/Xa_allele_frac.txt"))
in.mat.b<-fread(glue("/czlab/mleventh/TCGA_phase/{cohort}/AS_CN_analyze/review/Xi_allele_frac.txt"))

## bring in mutations
patterns <- c("OV", sub.genes,"Hugo_Symbol")
regex_pattern <- paste(patterns, collapse = "|")

# Read only matching rows
snvs <- fread(cmd = sprintf("grep -E '%s' TCGA_phase/somatic_mafs/consensus/combined_freeze_01_30_2026.refined_PM.dedup.msindel_annotated.intersection.tsv", regex_pattern),
              select=c("Hugo_Symbol","Variant_Classification","Tumor_Sample_Barcode",
                       "cohort_id","Is_microsatellite"))

snvs.ov<-snvs[snvs$cohort_id%in%c("OV")&
                !snvs$Is_microsatellite]

variant.hierarchy<-c("Frame_Shift_Ins","Frame_Shift_Del","Splice_Site",
                     "Nonsense_Mutation","In_Frame_Del","In_Frame_Ins",
                     "START_CODON_INS","START_CODON_SNP","DE_NOVO_START_OUT_FRAME",
                     "Nonstop_Mutation",
                     "Missense_Mutation","RNA","3'UTR",
                     "5'UTR","5'Flank","Intron","IGR","Silent",
                     "COULD_NOT_DETERMINE")
variant.cols<-c("Frame_Shift_Ins"="#ef8838","Frame_Shift_Del"="#ef8838",
                "Frame Shift"="#ef8838",
                "Splice_Site"="#924da1","Nonsense_Mutation"="#861f18",
                "In_Frame_Del"="#fdf962","In_Frame_Ins"="#fdf962",
                "In Frame Indel"="#fdf962",
                "START_CODON_INS"="#985c35","START_CODON_SNP"="#985c35",
                "DE_NOVO_START_OUT_FRAME"="#ef8838",
                "Nonstop_Mutation"="#ef8838",
                "Missense_Mutation"="#3c608d",
                "RNA"="#c9554d","3'UTR"="#1e1b6a","5'UTR"="#718936",
                "5'Flank"="#ab762e","Intron"="#5dc871",
                "IGR"="#5dc871","Silent"="#6aab54",
                "COULD_NOT_DETERMINE"="#6aab54")

heat.mat<-matrix(nrow=0,ncol=length(unique(dat.mat.a.fem$sample_id)))
for(i in 1:length(sub.genes)){
  interval<-gencode[gencode$gene_name%in%c(sub.genes[i])&gencode$V3%in%c("gene"),
                    c("chr","start","end")]
  
  interval$chr<-gsub("chr","",interval$chr)
  
  cn.interval.xi<-determine_anchor_overlap(in.mat.b,interval)
  cn.interval.xa<-determine_anchor_overlap(in.mat.a,interval)
  
  
  CN.xi<-in.mat.b[unique(cn.interval.xi$rep1_idx),]
  CN.xa<-in.mat.a[unique(cn.interval.xa$rep1_idx),]
  
  CN.xi.match<-CN.xi[,match(dat.mat.a.fem$sample_id,colnames(in.mat.b)),
                        with=FALSE]
  xi.medians<-matrixStats::colMedians(data.matrix(CN.xi.match),na.rm=TRUE)
  
  CN.xa.match<-CN.xa[,match(dat.mat.a.fem$sample_id,colnames(in.mat.a)),
                        with=FALSE]
  xa.medians<-matrixStats::colMedians(data.matrix(CN.xa.match),na.rm=TRUE)
  
  xi.vec<-rep("No Change",length(xi.medians))
  xi.vec[round(xi.medians)>round(auto.medians+auto.hap.stdev)]<-"Gain"
  xi.vec[round(xi.medians)<round(auto.medians-auto.hap.stdev)]<-"Loss"
  xi.vec[round(xi.medians)<round(auto.medians-auto.hap.stdev)&
           round(xi.medians)<=0]<-"Deletion"
  
  xa.vec<-rep("No Change",length(xa.medians))
  xa.vec[round(xa.medians)>round(auto.medians+auto.hap.stdev)]<-"Gain"
  xa.vec[round(xa.medians)<round(auto.medians-auto.hap.stdev)]<-"Loss"
  xa.vec[round(xa.medians)<round(auto.medians-auto.hap.stdev)&
           round(xa.medians)<=0]<-"Deletion"
  
  mut.sub<-snvs.ov[snvs.ov$Hugo_Symbol%in%sub.genes[i]]
  
  my_order_index <- order(factor(mut.sub$Variant_Classification, 
                                 levels = variant.hierarchy, ordered = TRUE))
  
  mut.sub.sort<-mut.sub[my_order_index,]
  mut.vec<-rep("No Change",length(xi.medians))
  
  for(varclass in unique(mut.sub$Variant_Classification)){
    mut.vec[colnames(CN.xa.match)%in%mut.sub$Tumor_Sample_Barcode[
      mut.sub$Variant_Classification%in%c(varclass)]]<-varclass
  }
  
  res.mat<-rbind(xi.vec,
                 xa.vec,
                 mut.vec)
  
  rownames(res.mat)<-c(paste0(sub.genes[i]," Xi CN"),
                       paste0(sub.genes[i]," Xa CN"),paste0(sub.genes[i]," mutation"))
  colnames(res.mat)<-colnames(CN.xa.match)
  
  heat.mat<-rbind(heat.mat,res.mat)
}

heat.mat<-gsub("_"," ",heat.mat)
heat.mat[heat.mat=="Frame Shift Ins"|heat.mat=="Frame Shift Del"]<-"Frame Shift"
custom_colors <- c("No Change" = "lightgrey", "Deletion" = "blue", "Loss"="lightblue",
                   "Gain"="red","Intron"="#5dc871","Missense Mutation"="#3c608d",
                   "3'UTR"="#1e1b6a","Frame Shift"="#ef8838",
                   "Silent"="#6aab54","5'Flank"="#ab762e","In Frame Del"="#fdf962")


heat.mat.order<-heat.mat[#c(1,4,7,2,5,8,3,6,9),
                         ,order(heat.mat[1,],heat.mat[4,],heat.mat[7,])]
#heat.mat.test<-gsub("\"","",heat.mat)
row.height<-0.2

condition.rows<-data.frame(factor(c(rep("SMC1A",3),rep("KDM5C",3),
                                    rep("DDX3X",3)),levels=c("SMC1A","KDM5C","DDX3X")))
rownames(heat.mat.order)<-gsub("SMC1A |KDM5C |DDX3X ","",rownames(heat.mat.order))

pdf("/czlab/mleventh/TCGA_phase/X_chrom_deseq/plots/OV_Xi_loss_Xa_exclusivity_difforder.pdf",
    width=6.9384,height=2.229167)
p1<-Heatmap(heat.mat.order,
            name="Alteration",
            #row_title = NULL,
            height=unit(1,"in"),
            row_gap = unit(1, "mm"),
            cluster_row_slices=FALSE,
            row_names_side="left",
            row_split=condition.rows,
            row_title_rot = 0,  
            row_title_gp = gpar(fontsize = 6),
            heatmap_legend_param = list(
              labels_gp = gpar(fontsize = 6),
              title_gp = gpar(fontsize = 6),
              ncol=2
            ),
            row_names_gp = gpar(fontsize = 6),
            column_names_gp = gpar(fontsize = 6),
            show_column_dend = FALSE,
            #breaks=breaks,
            #color=cols,
            #col=col_fun,
            col=custom_colors,
            show_row_names = TRUE,
            show_column_names=FALSE,
            column_names_rot = 60,
            cluster_columns = FALSE,
            cluster_rows=FALSE,
            use_raster=TRUE,raster_quality = 5
            #raster_by_magick=TRUE
            )

draw(p1)
dev.off()

## back of the envelope exclusivity tests
smc.xi.xa<-1-phyper(length(which(heat.mat.order["SMC1A Xa CN",]%in%c("Gain")&
                                 heat.mat.order["SMC1A Xi CN",]%in%c("Deletion")))-1,
                  length(which(heat.mat.order["SMC1A Xa CN",]%in%c("Gain"))),
                  ncol(heat.mat.order),length(which(heat.mat.order["SMC1A Xi CN",]%in%c("Deletion"))))

kdm.xi.xa<-1-phyper(length(which(heat.mat.order["KDM5C Xa CN",]%in%c("Gain")&
                                   heat.mat.order["KDM5C Xi CN",]%in%c("Deletion")))-1,
                    length(which(heat.mat.order["KDM5C Xa CN",]%in%c("Gain"))),
                    ncol(heat.mat.order),length(which(heat.mat.order["KDM5C Xi CN",]%in%c("Deletion"))))

ddx.xi.xa<-1-phyper(length(which(heat.mat.order["DDX3X Xa CN",]%in%c("Gain")&
                                   heat.mat.order["DDX3X Xi CN",]%in%c("Deletion")))-1,
                    length(which(heat.mat.order["DDX3X Xa CN",]%in%c("Gain"))),
                    ncol(heat.mat.order),length(which(heat.mat.order["DDX3X Xi CN",]%in%c("Deletion"))))

## overlap between dels and non-coding mutation

smc.xi.ncmut<-1-phyper(length(which(heat.mat.order["SMC1A mutation",]%in%c("Intron","3'UTR","5'Flank")&
                                   heat.mat.order["SMC1A Xi CN",]%in%c("Deletion")))-1,
                    length(which(heat.mat.order["SMC1A mutation",]%in%c("Intron","3'UTR","5'Flank"))),
                    ncol(heat.mat.order),length(which(heat.mat.order["SMC1A Xi CN",]%in%c("Deletion"))))

kdm.xi.ncmut<-1-phyper(length(which(heat.mat.order["KDM5C mutation",]%in%c("Intron","3'UTR","5'Flank")&
                                   heat.mat.order["KDM5C Xi CN",]%in%c("Deletion")))-1,
                    length(which(heat.mat.order["KDM5C mutation",]%in%c("Intron","3'UTR","5'Flank"))),
                    ncol(heat.mat.order),length(which(heat.mat.order["KDM5C Xi CN",]%in%c("Deletion"))))

ddx.xi.ncmut<-1-phyper(length(which(heat.mat.order["DDX3X mutation",]%in%c("Intron","3'UTR","5'Flank")&
                                   heat.mat.order["DDX3X Xi CN",]%in%c("Deletion")))-1,
                    length(which(heat.mat.order["DDX3X mutation",]%in%c("Intron","3'UTR","5'Flank"))),
                    ncol(heat.mat.order),length(which(heat.mat.order["DDX3X Xi CN",]%in%c("Deletion"))))

## overlap between dels and missense mutation

smc.xi.mimut<-1-phyper(length(which(heat.mat.order["SMC1A mutation",]%in%c("Missense Mutation")&
                                      heat.mat.order["SMC1A Xi CN",]%in%c("Deletion")))-1,
                       length(which(heat.mat.order["SMC1A mutation",]%in%c("Missense Mutation"))),
                       ncol(heat.mat.order),length(which(heat.mat.order["SMC1A Xi CN",]%in%c("Deletion"))))

kdm.xi.mimut<-1-phyper(length(which(heat.mat.order["KDM5C mutation",]%in%c("Missense Mutation")&
                                      heat.mat.order["KDM5C Xi CN",]%in%c("Deletion")))-1,
                       length(which(heat.mat.order["KDM5C mutation",]%in%c("Missense Mutation"))),
                       ncol(heat.mat.order),length(which(heat.mat.order["KDM5C Xi CN",]%in%c("Deletion"))))

ddx.xi.mimut<-1-phyper(length(which(heat.mat.order["DDX3X mutation",]%in%c("Missense Mutation")&
                                      heat.mat.order["DDX3X Xi CN",]%in%c("Deletion")))-1,
                       length(which(heat.mat.order["DDX3X mutation",]%in%c("Missense Mutation"))),
                       ncol(heat.mat.order),length(which(heat.mat.order["DDX3X Xi CN",]%in%c("Deletion"))))

## overlap between dels and damaging mutation

smc.xi.fsmut<-1-phyper(length(which(heat.mat.order["SMC1A mutation",]%in%c("Frame Shift")&
                                      heat.mat.order["SMC1A Xi CN",]%in%c("Deletion")))-1,
                       length(which(heat.mat.order["SMC1A mutation",]%in%c("Frame Shift"))),
                       ncol(heat.mat.order),length(which(heat.mat.order["SMC1A Xi CN",]%in%c("Deletion"))))

kdm.xi.fsmut<-1-phyper(length(which(heat.mat.order["KDM5C mutation",]%in%c("Frame Shift")&
                                      heat.mat.order["KDM5C Xi CN",]%in%c("Deletion")))-1,
                       length(which(heat.mat.order["KDM5C mutation",]%in%c("Frame Shift"))),
                       ncol(heat.mat.order),length(which(heat.mat.order["KDM5C Xi CN",]%in%c("Deletion"))))

ddx.xi.fsmut<-1-phyper(length(which(heat.mat.order["DDX3X mutation",]%in%c("Frame Shift")&
                                      heat.mat.order["DDX3X Xi CN",]%in%c("Deletion")))-1,
                       length(which(heat.mat.order["DDX3X mutation",]%in%c("Frame Shift"))),
                       ncol(heat.mat.order),length(which(heat.mat.order["DDX3X Xi CN",]%in%c("Deletion"))))

stat.res<-data.table(pval=c(smc.xi.xa,smc.xi.mimut,smc.xi.ncmut,
                            smc.xi.fsmut,kdm.xi.xa,kdm.xi.mimut,kdm.xi.ncmut,
                            kdm.xi.fsmut,ddx.xi.xa,ddx.xi.mimut,ddx.xi.ncmut,
                            ddx.xi.fsmut),
                     comparison=c("SMC1A Xi del v Xa gain","SMC1A Xi del v missense mutations",
                                  "SMC1A Xi del v noncoding mutations","SMC1A Xi del v frameshift",
                                  "KDM5C Xi del v Xa gain","KDM5C Xi del v missense mutations",
                                  "KDM5C Xi del v noncoding mutations","KDM5C Xi del v frameshift",
                                  "DDX3X Xi del v Xa gain","DDX3X Xi del v missense mutations",
                                  "DDX3X Xi del v noncoding mutations","DDX3X Xi del v frameshift"))
stat.res$padj<-p.adjust(stat.res$pval,method="fdr")
write.table(stat.res,"/czlab/mleventh/TCGA_phase/X_chrom_deseq/OV_xiloss_overlap_stats.txt",
                      sep='\t',quote=F,row.names=F)

### plot all recurrent mutations of ovarian cancer + the Xi deletions
autosome.order<-c("1p","1q","2p","2q","3p","3q","4p","4q","5p","5q",
                  "6p","6q","7p","7q","8p","8q","9p","9q",
                  "10p","10q","11p","11q","12p","12q","13q","14q","15q",
                  "16p","16q","17p","17q","18p","18q","19p","19q",
                  "20p","20q","21q","22q"#,"PAR1","PAR2"
)

ov.aneus<-c("1q","3q","4p","4q","5q","6p","6q","7q","8p","8q","9p","9q",
            "11p","11q","12p","13q","14q","15q","16p","16q","17p",
            "17q","18p","18q","19p","19q","20p","20q","22q")

dat.mat.a.fem<-dat.mat.a.fem[dat.mat.a.fem$cohort%in%c("OV"),]
dat.mat.X<-dat.mat.X[dat.mat.X$cohort%in%c("OV"),]
combine.auto<-dat.mat.a.fem[,
                            4:(ncol(dat.mat.a.fem))]+dat.mat.b[dat.mat.b$sample_id%in%
                                                                 dat.mat.a.fem$sample_id,4:(ncol(dat.mat.b))]

annotation.table<-fread("/czlab/mleventh/TCGA_phase/X_chrom_deseq/recover/arm_aneu_scores_xaiy.txt")
auto.aneu<-annotation.table[annotation.table$cohort%in%c("OV"),c("sample_id",ov.aneus),
                            with=FALSE]

combine.x<-dat.mat.X[dat.mat.X$sample_id%in%
                       dat.mat.a.fem$sample_id,c("Xap","Xaq","Xip","Xiq")]
x.bool.gain<-round(combine.x)>round(auto.medians+auto.hap.stdev)
x.bool.dt<-as.data.table(x.bool.gain)
x.bool.dt$cohort<-dat.mat.a.fem$cohort

xip.gain.vec<-x.bool.dt$Xip
names(xip.gain.vec)<-dat.mat.a.fem$sample_id

xiq.gain.vec<-x.bool.dt$Xiq
names(xip.gain.vec)<-dat.mat.a.fem$sample_id

gain.mat.x<-x.bool.dt[,lapply(.SD,mean,na.rm=TRUE),by=c("cohort"),
                      .SDcols=colnames(x.bool.dt)[
                        !colnames(x.bool.dt)%in%c("cohort")]]

x.bool.del<-round(combine.x)<round(auto.medians-auto.hap.stdev)&round(combine.x)==0
x.bool.dt<-as.data.table(x.bool.del)

x.bool.del.loss<-round(combine.x)<round(auto.medians-auto.hap.stdev)
x.bool.dt.loss<-as.data.table(x.bool.del.loss)
x.bool.dt$cohort<-dat.mat.a.fem$cohort
x.bool.dt$sample_id<-dat.mat.a.fem$sample_id
x.bool.dt.loss$cohort<-dat.mat.a.fem$cohort
x.bool.dt.loss$sample_id<-dat.mat.a.fem$sample_id

xip.del.vec<-x.bool.dt$Xip
xip.del.vec[xip.del.vec]<-(-2)
names(xip.del.vec)<-dat.mat.a.fem$sample_id

xiq.del.vec<-x.bool.dt$Xiq
xiq.del.vec[xiq.del.vec]<-(-2)
names(xip.del.vec)<-dat.mat.a.fem$sample_id

xip.del.vec[x.bool.dt.loss$Xip&!xip.del.vec%in%c(-2)]<-(-1)
names(xip.del.vec)<-dat.mat.a.fem$sample_id

xiq.del.vec[x.bool.dt.loss$Xiq&!xiq.del.vec%in%c(-2)]<-(-1)
names(xiq.del.vec)<-dat.mat.a.fem$sample_id

xip.del.vec[xip.gain.vec]<-1
xiq.del.vec[xiq.gain.vec]<-1

xip.del.vec[xip.del.vec%in%c("FALSE")]<-0
xiq.del.vec[xiq.del.vec%in%c("FALSE")]<-0

xi.dt<-data.table(sample_id=names(xip.del.vec),
                  Xip=xip.del.vec,Xiq=xiq.del.vec)

merge.aneu<-merge(auto.aneu,xi.dt,by=c("sample_id"))

## bring in mutations
patterns <- c("OV", sub.genes,"Hugo_Symbol")
regex_pattern <- paste(patterns, collapse = "|")

# Read only matching rows
snvs<-fread(paste0("TCGA_mutation_sigs/sig-pcawg-intersect-20260730/",
                   cohort,"_annotated_maf.txt"))

snvs.ov<-snvs[snvs$cohort_id%in%c("OV")&
                !snvs$Is_microsatellite]

variant.hierarchy<-c("Frame_Shift_Ins","Frame_Shift_Del","Splice_Site",
                     "Nonsense_Mutation","In_Frame_Del","In_Frame_Ins",
                     "START_CODON_INS","START_CODON_SNP","DE_NOVO_START_OUT_FRAME",
                     "Nonstop_Mutation",
                     "Missense_Mutation","RNA","3'UTR",
                     "5'UTR","5'Flank","Intron","IGR","Silent",
                     "COULD_NOT_DETERMINE")
variant.cols<-c("Frame_Shift_Ins"="#ef8838","Frame_Shift_Del"="#ef8838",
                "Frame Shift"="#ef8838",
                "Splice_Site"="#924da1","Nonsense_Mutation"="#861f18",
                "In_Frame_Del"="#fdf962","In_Frame_Ins"="#fdf962",
                "In Frame Indel"="#fdf962",
                "START_CODON_INS"="#985c35","START_CODON_SNP"="#985c35",
                "DE_NOVO_START_OUT_FRAME"="#ef8838",
                "Nonstop_Mutation"="#ef8838",
                "Missense_Mutation"="#3c608d",
                "RNA"="#c9554d","3'UTR"="#1e1b6a","5'UTR"="#718936",
                "5'Flank"="#ab762e","Intron"="#5dc871",
                "IGR"="#5dc871","Silent"="#6aab54",
                "COULD_NOT_DETERMINE"="#6aab54")

andy.cohort<-fread("CGC_ref/merged_driver_table.tsv")
wnt.anno<-andylist[andylist$`Hugo Symbol`%in%andy.cohort$HUGO_symbol[
  andy.cohort$OV_Andy|andy.cohort$OV_PanCan]&andylist$`Core Cancer Gene`==1,]

# annotation.table<-fread(
#   "/czlab/mleventh/TCGA_phase/X_chrom_deseq/X_count_table_all_cohort_matrix_OV_review_purity_mets.txt")

# wnt.anno<-data.table(cohort_id=rep(cohort.list,length(unique(wnt.cancer$HUGO_symbol))),
#                      gene=unique(wnt.cancer$HUGO_symbol))

wnt.anno<-data.table(cohort_id="OV",
                     gene=wnt.anno$`Hugo Symbol`)
for(chrt in unique(wnt.anno$cohort_id)){
  print(chrt)
  
  wnt.sub<-wnt.anno[wnt.anno$cohort_id%in%chrt,]
  
  driver.mut<-snvs.ov[snvs.ov$Hugo_Symbol%in%wnt.sub$gene,]
  
  annotation.lihc<-merge.aneu
  
  driver.mut<-driver.mut[driver.mut$Tumor_Sample_Barcode%in%annotation.lihc$sample_id,]
  driver.mat<-data.table()
  
  variant.hierarchy<-c("Frame_Shift_Ins","Frame_Shift_Del","Splice_Site",
                       "Nonsense_Mutation","In_Frame_Del","In_Frame_Ins",
                       "DE_NOVO_START_IN_FRAME",
                       "START_CODON_INS","START_CODON_SNP","DE_NOVO_START_OUT_FRAME",
                       "Nonstop_Mutation",
                       "Missense_Mutation",#"RNA",
                       "3'UTR",
                       "5'UTR","5'Flank","Intron","IGR",
                       "Silent",
                       "COULD_NOT_DETERMINE")
  variant.cols<-c("Frame_Shift_Ins"="#ef8838","Frame_Shift_Del"="#ef8838",
                  "Frame Shift"="#ef8838",
                  "Splice_Site"="#924da1","Nonsense_Mutation"="#861f18",
                  "In_Frame_Del"="#fdf962","In_Frame_Ins"="#fdf962",
                  "In Frame Indel"="#fdf962",
                  "START_CODON_INS"="#985c35","START_CODON_SNP"="#985c35",
                  "DE_NOVO_START_OUT_FRAME"="#ef8838",
                  "DE_NOVO_START_IN_FRAME"="#fdf962",
                  "Nonstop_Mutation"="#ef8838",
                  "Missense_Mutation"="#3c608d",
                  "RNA"="#c9554d","3'UTR"="#1e1b6a","5'UTR"="#718936",
                  "5'Flank"="#ab762e","Intron"="#5dc871",
                  "IGR"="#5dc871","Silent"="#6aab54",
                  "COULD_NOT_DETERMINE"="#6aab54")
  
  my_order_index <- order(factor(driver.mut$Variant_Classification, 
                                 levels = variant.hierarchy, ordered = TRUE))
  
  # Reorder the data frame using the index
  df_sorted_base <- driver.mut[my_order_index, ]
  
  driver.mat<-tidyr::pivot_wider(df_sorted_base,
                                 names_from = Tumor_Sample_Barcode,
                                 id_cols = Hugo_Symbol,
                                 values_from = Variant_Classification,
                                 values_fn = dplyr::first,
                                 values_fill = NA)
  
  #tmp.fill<-data.table()
  
  driver.mat<-driver.mat[driver.mat$Hugo_Symbol%in%wnt.sub$gene,]
  
  # tmp.mat<-matrix(NA,ncol=length(which(!annotation.lihc$sample_id%in%
  #                                        driver.mut$Tumor_Sample_Barcode)),
  #                 nrow=length(which(driver.mat$Hugo_Symbol%in%wnt.sub$gene)))
  # colnames(tmp.mat)<-annotation.lihc$sample_id[!annotation.lihc$sample_id%in%
  #                                                driver.mut$Tumor_Sample_Barcode]
  # 
  # driver.mat<-cbind(driver.mat,tmp.mat)
  
  aneu.mat<-t(data.matrix(merge.aneu[,2:ncol(merge.aneu),with=FALSE]))
  rownames(aneu.mat)<-colnames(merge.aneu)[2:ncol(merge.aneu)]
  colnames(aneu.mat)<-merge.aneu$sample_id
  
  aneu.mat.order<-aneu.mat[,match(colnames(driver.mat[,2:ncol(driver.mat)]),colnames(aneu.mat))]
  
  
  # tmp.match<-as.logical(x.gain.mat[1,match(colnames(driver.mat)[2:ncol(driver.mat)],
  #                                          colnames(x.gain.mat)),
  #                                  with=FALSE])
  # names(tmp.match)<-colnames(x.gain.mat[1,match(colnames(driver.mat)[2:ncol(driver.mat)],
  #                                               colnames(x.gain.mat)),
  #                                       with=FALSE])
  # 
  # x.gain.match<-data.matrix(t(as.numeric(tmp.match)))
  # rownames(x.gain.match)<-"Xa arm gain"
  # colnames(x.gain.match)<-names(tmp.match)
  
  driver.matrix<-as.matrix(driver.mat[,2:ncol(driver.mat)])
  rownames(driver.matrix)<-driver.mat$Hugo_Symbol
  
  driver.matrix[driver.matrix%in%c(
    "Frame_Shift_Ins","Frame_Shift_Del","DE_NOVO_START_OUT_FRAME")]<-"Frame Shift"
  driver.matrix[driver.matrix%in%c(
    "In_Frame_Del","In_Frame_Ins","DE_NOVO_START_IN_FRAME")]<-"In Frame Indel"
  
  ##hierarchicially cluster by X
  clust.res<-hclust(dist(t(aneu.mat.order[c("Xip","Xiq"),])))
  
  #x.mat.order<-aneu.mat.order[c("Xip","Xiq",ov.aneus),]
  x.mat.order<-aneu.mat.order[c("Xip","Xiq",ov.aneus),
                              order(aneu.mat.order["Xip",],aneu.mat.order["Xiq",])]
  
  driver.matrix.order<-driver.matrix[,order(aneu.mat.order["Xip",],aneu.mat.order["Xiq",])]
  
  # pdf(glue("/czlab/mleventh/TCGA_phase/X_chrom_deseq/{chrt}_mutation_wnt_overlap_allwnt.pdf"),
  #     width=9,height=7)
  row.height<-0.3
  mut.row.height<-0.3
  pdf(glue("/czlab/mleventh/TCGA_phase/X_chrom_deseq/OV_driver_overlaps.pdf"),
      width=6.7168,height=2.687500)
  custom_colors <- c("0" = "white", "1" = "red",
                     "-2" = "blue", "-1"="lightblue")
  p1<-Heatmap(x.mat.order,
              name="Arm-level\ncopy number",
              row_title = NULL,
              #height=unit(row.height,"in"),
              row_gap = unit(1, "mm"),
              cluster_row_slices=FALSE,
              col=custom_colors,
              heatmap_legend_param = list(
                at = c("0", "1", "-1", "-2"),    # The values in the matrix
                labels = c("No change", "Gain", "Loss", "Deletion"), # New names
                labels_gp = gpar(fontsize = 6),
                title_gp = gpar(fontsize = 6, fontface = "bold")
              ),
              row_names_gp = gpar(fontsize = 6),
              column_names_gp = gpar(fontsize = 6),
              show_column_dend = FALSE,
              #breaks=breaks,
              #color=cols,
              #col=col_fun,
              show_row_names = TRUE,
              show_column_names=FALSE,
              column_names_rot = 60,
              cluster_columns = FALSE,
              cluster_rows=FALSE
              #raster_by_magick=TRUE
  )
  
  #mut_colors <- c("0" = "white", "1" = "black")
  p2<-Heatmap(driver.matrix.order,
              name="mutation status",
              row_title = NULL,
              #height=unit(row.height,"in"),
              row_gap = unit(1, "mm"),
              cluster_row_slices=FALSE,
              #col=mut.cols,
              heatmap_legend_param = list(
                at = c("Frame Shift","Splice_Site",
                       "Nonsense_Mutation","In Frame Indel",
                       "START_CODON_SNP",
                       "Missense_Mutation","RNA","3'UTR",
                       "5'UTR","5'Flank","Intron","Silent"),    # The values in the matrix
                labels = c("Frame Shift","Splice Site",
                           "Nonsense Mutation","In Frame Indel",
                           "Start Codon SNP","Missense Mutation","RNA","3'UTR",
                           "5'UTR","5'Flank","Intron","Silent"), # New names
                labels_gp = gpar(fontsize = 6),
                title_gp = gpar(fontsize = 6, fontface = "bold")
              ),
              #breaks=breaks,
              col=variant.cols,
              row_names_gp = gpar(fontsize = 6),
              column_names_gp = gpar(fontsize = 6),
              #col=col_fun,
              show_row_names = TRUE,
              show_column_names=FALSE,
              column_names_rot = 60,
              cluster_columns = FALSE,
              cluster_rows=FALSE,
              #raster_by_magick=TRUE
  )
  
  draw(p1 %v% p2,gap = unit(0.5, "mm"))
  
  dev.off()
  
  
  pdf(glue("/czlab/mleventh/TCGA_phase/X_chrom_deseq/LIHC_anno_heats_recover_supplement.pdf"),
      width=7.135,height=3.083333)
  
  p2<-Heatmap(driver.matrix.order,
              name="mutation status",
              row_title = NULL,
              #height=unit(row.height,"in"),
              row_gap = unit(1, "mm"),
              cluster_row_slices=FALSE,
              #col=mut_colors,
              heatmap_legend_param = list(
                at = c("Frame Shift","Splice_Site",
                       "Nonsense_Mutation","In Frame Indel",
                       "START_CODON_SNP",
                       "Missense_Mutation","RNA","3'UTR",
                       "5'UTR","5'Flank","Intron","Silent"),    # The values in the matrix
                labels = c("Frame Shift","Splice Site",
                           "Nonsense Mutation","In Frame Indel",
                           "Start Codon SNP","Missense Mutation","RNA","3'UTR",
                           "5'UTR","5'Flank","Intron","Silent"), # New names
                labels_gp = gpar(fontsize = 6),
                title_gp = gpar(fontsize = 6, fontface = "bold")
              ),
              #breaks=breaks,
              col=variant.cols,
              row_names_gp = gpar(fontsize = 6),
              column_names_gp = gpar(fontsize = 6),
              #col=col_fun,
              show_row_names = TRUE,
              show_column_names=FALSE,
              column_names_rot = 60,
              cluster_columns = TRUE,
              cluster_rows=FALSE,
              #raster_by_magick=TRUE
  )
  
  draw(p1 %v% p2)
  
  dev.off()
  
  ## hypergeometric test of mutational overlap
  stat.table<-data.table()
  for(mut in unique(driver.mat$Hugo_Symbol)){
    background<-length(unique(merge.aneu$sample_id))
    trials<-merge.aneu$sample_id[which(merge.aneu$Xip==-2&
                                                  merge.aneu$Xiq==-2)]
    
    ctn.row<-driver.matrix[driver.mat$Hugo_Symbol%in%c(mut),]
    ctn.pop<-names(ctn.row[(which(ctn.row%in%c("Missense_Mutation","In_Frame_Del",
                                               "Frame Shift","In Frame Indel",
                                               "Nonsense_Mutation","Splice_Site",
                                               "Frame_Shift_Del","Frame_Shift_Ins",
                                               "START_CODON_SNP","DE_NOVO_START_OUT_FRAME",
                                               "In_Frame_Ins")))])
    # ctn.gain<-length(which(ctn.row%in%c("Missense_Mutation","In_Frame_Del",
    #                                     "Nonsense_Mutation")&
    #                          x.gain.mat[1,]==1))
    ctn.gain<-trials[trials%in%ctn.pop]
    
    # hyper.p<-pmin(hypergeom_test(length(ctn.gain),length(ctn.pop),
    #                         background,length(trials)),
    #               phyper(length(ctn.gain),length(ctn.pop),
    #                      background,length(trials)))
    
    hyper.p<-hypergeom_test(length(ctn.gain),length(ctn.pop),
                                 background,length(trials))
    
    if(length(ctn.gain)>0){
      tmp.stat<-data.table(gene=mut,pval=hyper.p)
      stat.table<-rbind(stat.table,tmp.stat)
    }
  }
  
  for(arm in ov.aneus){
    background<-length(unique(merge.aneu$sample_id))
    trials<-merge.aneu$sample_id[which(merge.aneu$Xip==-2&
                                         merge.aneu$Xiq==-2)]
    
    ctn.pop<-merge.aneu$sample_id[which(merge.aneu[[arm]]==1)]
    # ctn.gain<-length(which(ctn.row%in%c("Missense_Mutation","In_Frame_Del",
    #                                     "Nonsense_Mutation")&
    #                          x.gain.mat[1,]==1))
    ctn.gain<-trials[trials%in%ctn.pop]
    
    # hyper.p<-pmin(hypergeom_test(length(ctn.gain),length(ctn.pop),
    #                         background,length(trials)),
    #               phyper(length(ctn.gain),length(ctn.pop),
    #                      background,length(trials)))
    
    hyper.p<-hypergeom_test(length(ctn.gain),length(ctn.pop),
                            background,length(trials))
    
    if(length(ctn.gain)>0){
      tmp.stat<-data.table(gene=paste0(arm," gain"),pval=hyper.p)
      stat.table<-rbind(stat.table,tmp.stat)
    }
    
    ctn.pop<-merge.aneu$sample_id[which(merge.aneu[[arm]]==(-1))]
    # ctn.gain<-length(which(ctn.row%in%c("Missense_Mutation","In_Frame_Del",
    #                                     "Nonsense_Mutation")&
    #                          x.gain.mat[1,]==1))
    ctn.gain<-trials[trials%in%ctn.pop]
    
    # hyper.p<-pmin(hypergeom_test(length(ctn.gain),length(ctn.pop),
    #                         background,length(trials)),
    #               phyper(length(ctn.gain),length(ctn.pop),
    #                      background,length(trials)))
    
    hyper.p<-hypergeom_test(length(ctn.gain),length(ctn.pop),
                            background,length(trials))
    
    if(length(ctn.gain)>0){
      tmp.stat<-data.table(gene=paste0(arm," loss"),pval=hyper.p)
      stat.table<-rbind(stat.table,tmp.stat)
    }
  }
  
  stat.table$padj<-p.adjust(stat.table$pval,method="fdr")
  print(stat.table)
  
  write.table(stat.table,paste0("/czlab/mleventh/TCGA_phase/snv_associations/",
                                chrt,"_snv_xi_loss_overlap_alldriver.txt"),
              sep='\t',quote=F,row.names=F)
}