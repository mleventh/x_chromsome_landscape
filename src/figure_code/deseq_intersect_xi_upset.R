library(data.table)
library(ggplot2)
library(ComplexHeatmap)
library(fitdistrplus)

hypergeom_test<-function(x,m,n,k){
  # x: number of successes
  # m: number of successes in population
  # n: size of population
  # k: number of draws
  return(1-phyper(x-1,m,n-m,k))
}

gencode<-fread("/czdata/References/GRCh38/gencode/gencode.v25.annotation.gtf")

colnames(gencode)[c(1,4,5)]<-c("chr","start","end")
gencode$gene_name<-gsub(
  'gene_name \\\"|\\"',"",
  stringr::str_extract(gencode$V9,
              'gene_name \\"[0-9A-Za-z-\\.]+'))
#gencode$chr<-gsub("chr","",gencode$chr)

gencode.exon<-gencode[gencode$chr%in%c("chrX"),]

deseq.dir<-"/czlab/mleventh/TCGA_phase/X_chrom_deseq/nomol/november_freeze/"
deseq.files<-dir(deseq.dir)

deseq.lfc<-deseq.files[grepl("shrink_LFC",deseq.files)&
                         grepl("__*flat*.txt",deseq.files)]
xi.lfc<-deseq.lfc[grep("Xi",deseq.lfc)]

cohort.xi<-gsub("_flat","",stringr::str_extract(xi.lfc,"[A-Z]+_flat"))

## first test overlap of upregulated genes between Xa gain and Xi gain FDR 0.1,
## all cohorts, by cohort
sig.xi.up<-data.table()
intersec.list<-list()
background<-data.table()
for(i in 1:length(xi.lfc)){
  tmp.de.xi<-fread(paste0(deseq.dir,xi.lfc[i]))
  tmp.de.xi$cohort<-cohort.xi[i]
  tmp.sig.xi<-tmp.de.xi[tmp.de.xi$padj<0.1&tmp.de.xi$hgnc_symbol%in%
                          gencode.exon$gene_name,]
  
  intersec.list[[cohort.xi[i]]]<-tmp.sig.xi$hgnc_symbol[tmp.sig.xi$log2FoldChange>0]
  
  sig.xi.up<-rbind(sig.xi.up,tmp.sig.xi[tmp.sig.xi$log2FoldChange>0])
  
  background<-rbind(background,tmp.de.xi[tmp.de.xi$padj>0.1])
  
}

m3 = make_comb_mat(intersec.list)

escapees<-fread("/czdata/mleventh/X_escapee_dir/X_escape_genes_and_regions.txt")
escape<-escapees[escapees$`Reported XCI status`%in%c("Escape"),]

gencode.synonyms<-fread("ref/gencode_gene_synonyms.txt")

gencode.syn.escape<-gencode.synonyms[gencode.synonyms$`Gene Synonym`%in%escape$`Gene name`]


more.escapees<-fread("/czlab/taiqi/refine_pipline/gene_specific_comparison_summary.csv")

intersec.list[["known escapees"]]<-unique(c(escape$`Gene name`,more.escapees$gene,"PUDP",
                                            "ANOS1"
                                            ))

m3 = make_comb_mat(intersec.list)
prot.comb.size<-comb_size(make_comb_mat(intersec.list))

mat.order<-m3[prot.comb.size>2]

mat.order.sums<-rowSums(mat.order)

pdf("/czlab/mleventh/TCGA_phase/X_chrom_deseq/plots/november_freeze/Xi_linear_genes_upset.pdf",
    width=3.760417,height=3.364583)
UpSet(mat.order,
      comb_order = order(-prot.comb.size[prot.comb.size>2]),
      row_names_gp = gpar(fontsize = 6, col = "black"),
      column_names_gp = gpar(fontsize = 6, col="black"),
      top_annotation = upset_top_annotation(mat.order,
                                            axis_param = list(gp = gpar(fontsize = 6)),
                                            annotation_name_gp=gpar(fontsize=6),
                                            height = unit(0.35, "in")),
      right_annotation = upset_right_annotation(mat.order,
                                                axis_param = list(gp = gpar(fontsize = 6)),
                                                annotation_name_gp=gpar(fontsize=6),
                                                width=unit(0.3,"in"))
      )
dev.off()

## now compare to putative escape genes
cohort.list<-c("ACC",
               "BLCA","LGG","BRCA","CESC","CHOL","CRC","ESCA","GBM",
               "HNSC","KICH","KIRC","KIRP","LIHC","LUAD","LUSC","DLBC","MESO",
               "OV","PAAD","PCPG","SARC","SKCM",
               "STAD","THYM","THCA","UCS","UCEC","UVM")

escape.cand<-data.table()
escape.list<-list()

# cand.files<-dir("/czlab/taiqi/classify_sensitivity_update/corr1cnbp/",
#                 pattern="_0.9_control_11_newbp_update_gene_level_addsamples_corr1cnbp")

# cand.files<-dir("/czlab/taiqi/cell_fraction_correction/",
#                 pattern="_0.9_cf_corr_0901.csv")

cand.files<-dir("/czlab/taiqi/refine_pipline/",
                pattern="_0.9_cf_corr_filter_all_potential_escape.csv")


for(cohort in cohort.list){
  # in.cand<-fread(paste0(
  #   "/czlab/mleventh/TCGA_phase/X_chrom_deseq/recover/biallelic_dist_test/gene_escapees_by_cohort/",
  #   cohort,"_escapees_by_cohort.txt"))
  
  # if(file.exists(paste0("/czlab/taiqi/classify_sensitivity_update/corr1cnbp/",cohort,
  #                       "_0.9_control_11_newbp_update_gene_level_addsamples_corr1cnbp.csv"))){
    # in.cand<-fread(paste0("/czlab/taiqi/classify_sensitivity_update/corr1cnbp/",cohort,
    #                       "_0.9_control_11_newbp_update_gene_level_addsamples_corr1cnbp.csv"))
  
  # if(file.exists(paste0("/czlab/taiqi/cell_fraction_correction/",cohort,
  #                       "_0.9_cf_corr_0901.csv"))){
    # in.cand<-fread(paste0("/czlab/taiqi/cell_fraction_correction/",cohort,
    #                       "_0.9_cf_corr_0901.csv"))
  
  if(file.exists(paste0("/czlab/taiqi/refine_pipline/",cohort,
                        "_0.9_cf_corr_filter_all_potential_escape.csv"))){
    in.cand<-fread(paste0("/czlab/taiqi/refine_pipline/",cohort,
                          "_0.9_cf_corr_filter_all_potential_escape.csv"))
    
    candidates<-in.cand[in.cand$FDR_1xi1xa<0.1&
                          in.cand$control,]
    
    ## remove rt examples
    
    
    # candidates<-in.cand[in.cand$biallelic_expression_x_null|in.cand$biallelic_expression_x_del_intact|
    #                       in.cand$biallelic_expression_x_flat,]
    candidates$cohort<-cohort
    
    escape.cand<-rbind(escape.cand,candidates,fill=TRUE)
    
    if(nrow(candidates)>0){
      escape.list[[cohort]]<-candidates$gene
    }
  }
}

# escapees<-fread("/czdata/mleventh/X_escapee_dir/X_escape_genes_and_regions.txt")
# escape<-escapees[escapees$`Reported XCI status`%in%c("Escape"),]
# 
# escape.list[["known escapees"]]<-escape$`Gene name`

m3 = make_comb_mat(escape.list)
prot.comb.size<-comb_size(make_comb_mat(escape.list))

mat.order<-m3[prot.comb.size>=2]

mat.order.sums<-rowSums(mat.order)

# pdf("/czlab/mleventh/TCGA_phase/X_chrom_deseq/plots/XCI_erosion_groups.pdf",
#     width=4.041667,height=3.541667)
pdf("/czlab/mleventh/TCGA_phase/X_chrom_deseq/plots/XCI_erosion_groups_revise_sept_update.pdf",
    width=2.489583,height=4.229167)
UpSet(mat.order,
      comb_order = order(-prot.comb.size[prot.comb.size>=2]
                         ),
      row_names_gp = gpar(fontsize = 6, col = "black"),
      column_names_gp = gpar(fontsize = 6, col="black"),
      top_annotation = upset_top_annotation(mat.order,
                                            axis_param = list(gp = gpar(fontsize = 6)),
                                            annotation_name_gp=gpar(fontsize=6)),
      right_annotation = upset_right_annotation(mat.order,
                                                axis_param = list(gp = gpar(fontsize = 6)),
                                                annotation_name_gp=gpar(fontsize=6))
)
dev.off()

## combine, consider union of DEGs and XCI erosion
union.list<-modifyList(intersec.list,escape.list)

m3 = make_comb_mat(union.list)
prot.comb.size<-comb_size(make_comb_mat(union.list))

mat.order<-m3[prot.comb.size>2]

mat.order.sums<-rowSums(mat.order)

pdf("/czlab/mleventh/TCGA_phase/X_chrom_deseq/plots/escapee_union_set_revise.pdf",
    width=5.583333,height=4.197917)
UpSet(mat.order,
      comb_order = order(-prot.comb.size[prot.comb.size>2]
      ),
      row_names_gp = gpar(fontsize = 6, col = "black"),
      column_names_gp = gpar(fontsize = 6, col="black"),
      top_annotation = upset_top_annotation(mat.order,
                                            axis_param = list(gp = gpar(fontsize = 6)),
                                            annotation_name_gp=gpar(fontsize=6)),
      right_annotation = upset_right_annotation(mat.order,
                                                axis_param = list(gp = gpar(fontsize = 6)),
                                                annotation_name_gp=gpar(fontsize=6))
)
dev.off()

## find genes that were reactivated because of a somatic rearrangement
complex.samples<-fread("/czlab/mleventh/TCGA_phase/X_chrom_deseq/TCGA_breakpoints/november_freeze/TCGA_CN_verified_breakpoints_chromothripsis_classify_stricter_bp_strandinfo.txt")
complex.samples<-complex.samples[!duplicated(complex.samples$sample_id)]

complex.all.bps<-fread("/czlab/mleventh/TCGA_phase/X_chrom_deseq/TCGA_breakpoints/november_freeze/TCGA_CN_verified_breakpoints_rescue_stricter_bp_strandinfo.txt")

chr.arms<-fread("/czdata/References/GRCh38/ChrArms.txt")
x.bound<-chr.arms$right[chr.arms$label%in%c("chrXp")]

anno.seg<-data.table()

footprints<-data.table()
for(cohort in unique(complex.samples$cohort)){
  # if(file.exists(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/recover/biallelic_dist_test/comprehensive_background/",
  #                       cohort,"_biallelic_complex_seg_annotated_comprehensive_test.txt"))){
  #   tmp.seg<-fread(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/recover/biallelic_dist_test/comprehensive_background/",
  #                         cohort,"_biallelic_complex_seg_annotated_comprehensive_test.txt"))
  # 
  # if(file.exists(paste0("/czlab/taiqi/classify_sensitivity_update/corr1cnbp/",cohort,
  #                       "_0.9_control_11_newbp_update_gene_level_addsamples_corr1cnbp.csv"))){
  #   tmp.seg<-fread(paste0("/czlab/taiqi/classify_sensitivity_update/corr1cnbp/",cohort,
  #                         "_0.9_control_11_newbp_update_gene_level_addsamples_corr1cnbp.csv"))
  # if(file.exists(paste0("/czlab/taiqi/cell_fraction_correction/",cohort,
  #                       "_0.9_cf_corr_0901.csv"))){
  #   tmp.seg<-fread(paste0("/czlab/taiqi/cell_fraction_correction/",cohort,
  #                         "_0.9_cf_corr_0901.csv"))
  
  if(file.exists(paste0("/czlab/taiqi/refine_pipline/",cohort,
                        "_0.9_cf_corr_filter_all_potential_escape.csv"))){
    tmp.seg<-fread(paste0("/czlab/taiqi/refine_pipline/",cohort,
                          "_0.9_cf_corr_filter_all_potential_escape.csv"))
    tmp.seg$cohort<-cohort
    anno.seg<-rbind(anno.seg,tmp.seg,fill=TRUE)
    
    # footprint.bps<-fread(paste0(
    #   "/czdata/mleventh/TCGA_phase/SV_full_filter/Merged_SV_tsv/footprint_anno/",
    #   cohort,"_footprints.txt"))
    # footprint.bps$cohort<-cohort
    # footprints<-rbind(footprints,footprint.bps)
    
  }
}

participants<-dir("TCGA_terra_metadata/",pattern="participant.tsv")
participant.tables<-data.table()

for(i in 1:length(participants)){
  tmp.part<-fread(paste0("TCGA_terra_metadata/",participants[i]))
  participant.tables<-rbind(tmp.part,participant.tables,
                            fill=TRUE)
}

classify.merge<-merge(anno.seg,complex.samples[,
                                               c("sample_id","chromothripsis_status","xip_count",
                                                 "xiq_count","xap_count","xaq_count",
                                                 "xp_unphased_count","xq_unphased_count")],by=c("sample_id"))

classify.rearranged<-classify.merge[grepl("Complex alterations on Xa and Xi|Complex alterations on Xi",
                                          classify.merge$chromothripsis_status.y)&
                                      classify.merge$sample_id%in%complex.all.bps$sample_id[
                                        complex.all.bps$breakpoint_type%in%c("rearrangement")
                                      ]]

classify.rearranged<-classify.merge[(grepl("Complex alterations on Xa and Xi|Complex alterations on Xi",
                                          classify.merge$chromothripsis_status.y)|
                                      classify.merge$sample_id%in%complex.all.bps$sample_id[
                                        complex.all.bps$breakpoint_type%in%c("rearrangement")&
                                          complex.all.bps$breakpoint_phase%in%c("Xi")
                                      ])]

## add patients with biallelic and recip transloc

escape.gene.by.sample<-data.table()
rearrange.genelist<-list()
total.recip<-data.table()
for(cohort in cohort.list){
  # tmp.genes<-fread(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/recover/biallelic_dist_test/gene_escapees_by_sample/",
  #                  cohort,"_escapees_by_sample.txt"))
  # if(file.exists(paste0("/czlab/taiqi/cell_fraction_correction/",cohort,
  #                       "_0.9_cf_corr_0901.csv")))
  # tmp.genes<-fread(paste0("/czlab/taiqi/cell_fraction_correction/",cohort,
  #                         "_0.9_cf_corr_0901.csv"))
  
  if(file.exists(paste0("/czlab/taiqi/refine_pipline/",cohort,
                        "_0.9_cf_corr_filter_all_potential_escape.csv"))){
    tmp.genes<-fread(paste0("/czlab/taiqi/refine_pipline/",cohort,
                          "_0.9_cf_corr_filter_all_potential_escape.csv"))
  }
  
  recip<-fread(paste0("TCGA_chromoplexy/august_update/footprint/permissive/",cohort,
                      "_bp_config_two_way_transloc_candidate_lenient_nolim_insert_remove.txt"))
  recip$cohort<-cohort
  total.recip<-rbind(total.recip,recip,fill=TRUE)

  x.auto.recip<-recip[recip$chr%in%c("X")&!recip$chr_rearrange%in%c("X"),]
  
  recip.biall<-anno.seg[anno.seg$sample_id%in%x.auto.recip$individual&
                        anno.seg$FDR_1xi1xa<0.1]
    
  # tmp.rearrange<-tmp.genes[tmp.genes$sample_id%in%classify.rearranged$sample_id&
  #                            (tmp.genes$biallelic_expression_x_del_intact|
  #                               tmp.genes$biallelic_expression_x_flat|
  #                               tmp.genes$biallelic_expression_x_null)]
  
  tmp.rearrange<-tmp.genes[tmp.genes$sample_id%in%classify.rearranged$sample_id&
                             tmp.genes$FDR_1xi1xa<0.1]
  
  rearrange.genelist[[cohort]]<-unique(c(tmp.rearrange$gene[!(tmp.rearrange$gene%in%
                                                              escape$`Gene name`|
                                                              tmp.rearrange$gene%in%
                                                                more.escapees$gene)],
                                         recip.biall$gene[!(recip.biall$gene%in%
                                                              escape$`Gene name`|
                                                              recip.biall$gene%in%
                                                              more.escapees$gene)]))
}

#rearrange.genelist[["known escapees"]]<-escape$`Gene name`

m3 = make_comb_mat(rearrange.genelist)
prot.comb.size<-comb_size(make_comb_mat(rearrange.genelist))

mat.order<-m3[prot.comb.size>=2]

mat.order.sums<-rowSums(mat.order)

# pdf("/czlab/mleventh/TCGA_phase/X_chrom_deseq/plots/escapee_rearrange_set_revise_rt_nov_update.pdf",
#     width=3.260417,height=4.239583)
pdf("/czlab/mleventh/TCGA_phase/X_chrom_deseq/plots/escapee_rearrange_set_revise_rt_nov_update.pdf",
    width=3.572917,height=3.364583)
UpSet(mat.order,
      comb_order = order(-prot.comb.size[prot.comb.size>=2]
      ),
      row_names_gp = gpar(fontsize = 6, col = "black"),
      column_names_gp = gpar(fontsize = 6, col="black"),
      top_annotation = upset_top_annotation(mat.order,
                                            axis_param = list(gp = gpar(fontsize = 6)),
                                            annotation_name_gp=gpar(fontsize=6),
                                            height=unit(0.2,"in")),
      right_annotation = upset_right_annotation(mat.order,
                                                axis_param = list(gp = gpar(fontsize = 6)),
                                                annotation_name_gp=gpar(fontsize=6),
                                                width=unit(0.25,"in"))
)
dev.off()


## how much overlap is there between the three modes??
gain.gene.list<-unique(unlist(intersec.list))
#erosion.gene.list<-unique(unlist(escape.list))
rearrange.gene.list<-unique(unlist(rearrange.genelist))

p.gain.ero<-hypergeom_test(length(which(gain.gene.list%in%erosion.gene.list)),
                           length(erosion.gene.list),length(unique(c(gain.gene.list,erosion.gene.list))),
                           length(gain.gene.list))

c(length(which(gain.gene.list%in%erosion.gene.list)),
  length(erosion.gene.list),length(unique(c(gain.gene.list,erosion.gene.list))),
  length(gain.gene.list))

p.rearr.ero<-hypergeom_test(length(which(rearrange.gene.list%in%erosion.gene.list)),
                           length(erosion.gene.list),length(unique(c(rearrange.gene.list,erosion.gene.list))),
                           length(rearrange.gene.list))
c(length(which(rearrange.gene.list%in%erosion.gene.list)),
  length(erosion.gene.list),length(unique(c(rearrange.gene.list,erosion.gene.list))),
  length(rearrange.gene.list))

p.rearr.gain<-hypergeom_test(length(which(rearrange.gene.list%in%gain.gene.list)),
                            length(gain.gene.list),length(unique(c(rearrange.gene.list,gain.gene.list))),
                            length(rearrange.gene.list))

c(length(which(rearrange.gene.list%in%gain.gene.list)),
  length(gain.gene.list),length(unique(c(rearrange.gene.list,gain.gene.list))),
  length(rearrange.gene.list))

## permutation test for 3-way overlap
perm.count<-0
total.overlap<-length(unique(gain.gene.list[gain.gene.list%in%rearrange.gene.list&
                                              gain.gene.list%in%erosion.gene.list]))

set.seed(42)
perm.num<-1e3
for(i in 1:perm.num){
  sim.xi<-sample(gencode$gene_name[gencode$chr%in%c("chrX")],
                 length(unique(gain.gene.list)),replace=FALSE)
  sim.rearr<-sample(gencode$gene_name[gencode$chr%in%c("chrX")],
                    length(unique(rearrange.gene.list)),replace=FALSE)
  sim.ero<-sample(gencode$gene_name[gencode$chr%in%c("chrX")],
                    length(unique(erosion.gene.list)),replace=FALSE)
  
  random.intersec<-sim.xi[sim.xi%in%sim.rearr&sim.xi%in%sim.ero]
  
  if(length(random.intersec)>total.overlap){
    perm.count<-perm.count+1
  }
}

perm.p<-perm.count/perm.num

complete.list<-list(`Xi gain`=gain.gene.list,
                    `XCI erosion`=erosion.gene.list,
                    `somatic rearrangement`=rearrange.gene.list)

m3 = make_comb_mat(complete.list)
prot.comb.size<-comb_size(make_comb_mat(complete.list))

mat.order<-m3
mat.order.sums<-rowSums(mat.order)

pdf("/czlab/mleventh/TCGA_phase/X_chrom_deseq/plots/combine_mode_set_revise_rt_aug_update.pdf",
    width=2.770833,height=2.239583)
UpSet(mat.order,
      comb_order = order(-prot.comb.size
      ),
      row_names_gp = gpar(fontsize = 6, col = "black"),
      column_names_gp = gpar(fontsize = 6, col="black"),
      top_annotation = upset_top_annotation(mat.order,
                                            axis_param = list(gp = gpar(fontsize = 6)),
                                            annotation_name_gp=gpar(fontsize=6)),
      right_annotation = upset_right_annotation(mat.order,
                                                axis_param = list(gp = gpar(fontsize = 6)),
                                                annotation_name_gp=gpar(fontsize=6))
)
dev.off()


## see which of the new escapees are known, recurrent somatic mutations
total.escape<-rbind(escape.cand,sig.xi.up,fill=TRUE)
total.escape$gene_name[
  is.na(total.escape$gene)]<-total.escape$hgnc_symbol[is.na(total.escape$gene)]

total.nodup<-total.escape[!duplicated(total.escape[,c("gene","cohort")])]

#andylist<-fread("CGC_ref/merged_driver_table.tsv")
andylist<-fread("CGC_ref/Oncogene_list_cancerGeneList.tsv")
oncogene<-andylist[andylist$`Gene Type`%in%c("ONCOGENE")&
                     andylist$`Core Cancer Gene`==1]

# oncogene<-andylist[(grepl("oncogene",andylist$`Role in Cancer CGC`)|
#                      andylist$`Role in Cancer PanCan`%in%c("oncogene"))&
#                       !(grepl("TSG",andylist$`Role in Cancer CGC`)|
#                           andylist$`Role in Cancer PanCan`%in%c("tsg","possible tsg"))]

## test if any oncogenes undergo XCI reversal
xci.onco<-data.table()
for(cohort in cohort.list){
  
  if(cohort%in%names(intersec.list)){
    sub.genes<-intersec.list[[cohort]]
    
    sub.onco<-sub.genes[sub.genes%in%oncogene$HUGO_symbol]
    
    tmp.table<-data.table(gene=sub.onco,cohort=cohort,escape_route="Xi gain")
    
    xci.onco<-rbind(xci.onco,tmp.table)
  }
  
  if(cohort%in%names(escape.list)){
    sub.genes<-escape.list[[cohort]]
    
    sub.onco<-sub.genes[sub.genes%in%oncogene$HUGO_symbol]
    
    tmp.table<-data.table(gene=sub.onco,cohort=cohort,escape_route="XCI erosion")
    
    xci.onco<-rbind(xci.onco,tmp.table)
  }
  
  if(cohort%in%names(rearrange.genelist)){
    sub.genes<-rearrange.genelist[[cohort]]
    
    sub.onco<-sub.genes[sub.genes%in%oncogene$HUGO_symbol]
    
    tmp.table<-data.table(gene=sub.onco,cohort=cohort,escape_route="Somatic rearrangement")
    
    xci.onco<-rbind(xci.onco,tmp.table)
  }
}

onco.mat<-tidyr::pivot_wider(xci.onco,
  names_from = cohort, 
  values_from = escape_route,
  values_fn = function(x) paste(sort(x), collapse = ", "),
  values_fill = "No escape"
)

variant.cols<-c("No escape"="lightgrey","XCI erosion"="#1f77b4",
                "Xi gain"="#ff7f0e","Somatic rearrangement"="#d62728",
                "Somatic rearrangement, XCI erosion"="#9467bd","XCI erosion, Xi gain"="#8c564b")

dat.mat<-as.matrix(onco.mat[,2:ncol(onco.mat)])
rownames(dat.mat)<-onco.mat$gene

pdf("/czlab/mleventh/TCGA_phase/X_chrom_deseq/plots/Oncogene_escape_lenient_revise_rt.pdf",
    width=4.062500,height=2.239583)
Heatmap(dat.mat,
            name="escape mechanism",
            row_title = NULL,
            row_gap = unit(1, "mm"),
            cluster_row_slices=FALSE,
            #col=mut_colors,
            heatmap_legend_param = list(
              at = c("No escape","XCI erosion","Xi gain",
                     "Somatic rearrangement","Somatic rearrangement, XCI erosion",
                     "XCI erosion, Xi gain"),
              labels_gp = gpar(fontsize = 6),
              title_gp = gpar(fontsize = 6, fontface = "bold")
            ),
            #breaks=breaks,
            col=variant.cols,
            row_names_gp = gpar(fontsize = 6),
            column_names_gp = gpar(fontsize = 6),
            #col=col_fun,
            show_row_names = TRUE,
            show_column_names=TRUE,
            column_names_rot = 60,
            cluster_columns = TRUE,
            cluster_rows=TRUE,
            #raster_by_magick=TRUE
)
dev.off()

## be stricter, oncogene must be in the tissue
xci.onco<-data.table()

colnames(oncogene)<-gsub("COADREAD","CRC",colnames(oncogene))
for(cohort in cohort.list){
  
  if(cohort%in%names(intersec.list)){
    sub.genes<-intersec.list[[cohort]]
    
    sub.onco<-sub.genes[sub.genes%in%oncogene$HUGO_symbol[oncogene[[paste0(cohort,"_Andy")]]|
                                                            oncogene[[paste0(cohort,"_PanCan")]]|
                                                            oncogene[[paste0("PANCAN","_PanCan")]]|
                                                            oncogene[[paste0("PANCAN","_Andy")]]]]
    
    tmp.table<-data.table(gene=sub.onco,cohort=cohort,escape_route="Xi gain")
    
    xci.onco<-rbind(xci.onco,tmp.table)
  }
  
  if(cohort%in%names(escape.list)){
    sub.genes<-escape.list[[cohort]]
    
    sub.onco<-sub.genes[sub.genes%in%oncogene$HUGO_symbol[oncogene[[paste0(cohort,"_Andy")]]|
                                                            oncogene[[paste0(cohort,"_PanCan")]]|
                                                            oncogene[[paste0("PANCAN","_PanCan")]]|
                                                            oncogene[[paste0("PANCAN","_Andy")]]]]
    
    tmp.table<-data.table(gene=sub.onco,cohort=cohort,escape_route="XCI erosion")
    
    xci.onco<-rbind(xci.onco,tmp.table)
  }
  
  if(cohort%in%names(escape.list)){
    sub.genes<-rearrange.genelist[[cohort]]
    
    sub.onco<-sub.genes[sub.genes%in%oncogene$HUGO_symbol[oncogene[[paste0(cohort,"_Andy")]]|
                                                            oncogene[[paste0(cohort,"_PanCan")]]|
                                                            oncogene[[paste0("PANCAN","_PanCan")]]|
                                                            oncogene[[paste0("PANCAN","_Andy")]]]]
    
    tmp.table<-data.table(gene=sub.onco,cohort=cohort,escape_route="Somatic rearrangement")
    
    xci.onco<-rbind(xci.onco,tmp.table)
  }
}

onco.mat<-tidyr::pivot_wider(xci.onco,
                             names_from = cohort, 
                             values_from = escape_route,
                             values_fn = function(x) paste(sort(x), collapse = ", "),
                             values_fill = "No escape"
)

variant.cols<-c("No escape"="lightgrey","XCI erosion"="#1f77b4",
                "Xi gain"="#ff7f0e","Somatic rearrangement"="#d62728",
                "Somatic rearrangement, XCI erosion"="#9467bd","XCI erosion, Xi gain"="#8c564b")

dat.mat<-as.matrix(onco.mat[,2:ncol(onco.mat)])
rownames(dat.mat)<-onco.mat$gene

pdf("/czlab/mleventh/TCGA_phase/X_chrom_deseq/plots/Oncogene_escape_tissue_spec.pdf",
    width=4.708333,height=2.239583)
Heatmap(dat.mat,
        name="escape mechanism",
        row_title = NULL,
        row_gap = unit(1, "mm"),
        cluster_row_slices=FALSE,
        #col=mut_colors,
        heatmap_legend_param = list(
          at = c("No escape","XCI erosion","Xi gain",
                 "Somatic rearrangement","Somatic rearrangement, XCI erosion",
                 "XCI erosion, Xi gain"),
          labels_gp = gpar(fontsize = 6),
          title_gp = gpar(fontsize = 6, fontface = "bold")
        ),
        #breaks=breaks,
        col=variant.cols,
        row_names_gp = gpar(fontsize = 6),
        column_names_gp = gpar(fontsize = 6),
        #col=col_fun,
        show_row_names = TRUE,
        show_column_names=TRUE,
        column_names_rot = 60,
        cluster_columns = TRUE,
        cluster_rows=TRUE,
        #raster_by_magick=TRUE
)
dev.off()

cgc.total<-total.nodup[total.nodup$gene_name%in%andylist$HUGO_symbol[andylist$PANCAN_Andy|
                                                                       andylist$PANCAN_PanCan|
                                                                       andylist$PanCan]&
                         !total.nodup$gene_name%in%escape$`Gene name`,]

known.escape.cgc<-andylist[andylist$HUGO_symbol%in%escape$`Gene name`]

## also see which are known germline 
path.tcga<-fread("pathogenic_variants_TCGA/TCGA_WGS_ClinVar_PLP_2026_with_reads.tsv")
total.nodup[total.nodup$gene_name%in%path.tcga$Gene,]

path.inocras<-fread("pathogenic_variants_TCGA/Inocras_CPGs.txt",header=FALSE)
total.nodup[total.nodup$gene_name%in%path.inocras$V1,]

## test which genes have more biallelic expression than expected by chance
# p(gene | any biallelic expression) = p(gene \cup any biallellic)*p(any biallelic expression)

total.genes<-data.table()
for(cohort in cohort.list){
  # in.cand<-fread(paste0(
  #   "/czlab/mleventh/TCGA_phase/X_chrom_deseq/recover/biallelic_dist_test/gene_escapees_by_cohort/",
  #   cohort,"_escapees_by_cohort.txt"))
  
  # if(file.exists(paste0("/czlab/taiqi/classify_sensitivity_update/corr1cnbp/",cohort,
  #                       "_0.9_control_11_newbp_update_gene_level_addsamples_corr1cnbp_uptodate.csv"))){
  #   in.cand<-fread(paste0("/czlab/taiqi/classify_sensitivity_update/corr1cnbp/",cohort,
  #                         "_0.9_control_11_newbp_update_gene_level_addsamples_corr1cnbp_uptodate.csv"))
  
  # if(file.exists(paste0("/czlab/taiqi/cell_fraction_correction/",cohort,
  #                       "_0.9_cf_corr_0901.csv"))){
  #   in.cand<-fread(paste0("/czlab/taiqi/cell_fraction_correction/",cohort,
  #                         "_0.9_cf_corr_0901.csv"))
    
  if(file.exists(paste0("/czlab/taiqi/refine_pipline/",cohort,
                        "_0.9_cf_corr_filter_all_potential_escape.csv"))){
    in.cand<-fread(paste0("/czlab/taiqi/refine_pipline/",cohort,
                          "_0.9_cf_corr_filter_all_potential_escape.csv"))
      
    candidates<-in.cand
    candidates$cohort<-cohort
    
    total.genes<-rbind(total.genes,candidates,fill=TRUE)
  }
}

## generate ecdf of proportions from genes that aren't degs by cohort, do this by cohort
recurrent.test<-data.table()
for(chrt in cohort.list){
  test.genes<-total.genes[total.genes$cohort%in%c(chrt)#&
                            #total.genes$sample_id%in%complex.all.bps$sample_id
                          ,]
  background.genes<-total.genes[#total.genes$gene%in%background$hgnc_symbol[background$cohort%in%chrt]&
                                  total.genes$cohort%in%c(chrt)&
                                  !total.genes$gene%in%escape$`Gene name`&
                                  !total.genes$gene%in%more.escapees$gene#&
                                  #total.genes$sample_id%in%complex.all.bps$sample_id
                                  ]
  
  background.counts<-background.genes[,.N,by=c("gene")]
  background.biall<-background.genes[background.genes$FDR_1xi1xa<0.1,.N,by=c("gene")]
  
  test.counts<-test.genes[,.N,by=c("gene")]
  test.biall<-test.genes[test.genes$FDR_1xi1xa<0.1,.N,by=c("gene")]
  
  merge.test<-merge(test.counts,test.biall,by=c("gene"),all=TRUE)
  merge.test$N.y[is.na(merge.test$N.y)]<-0
  merge.test$prop<-merge.test$N.y/merge.test$N.x
    
  merge.backs<-merge(background.counts,background.biall,
                     by=c("gene"),all=TRUE)
  merge.backs$N.y[is.na(merge.backs$N.y)]<-0
  merge.backs$prop<-merge.backs$N.y/merge.backs$N.x
  # ecdf.fx<-ecdf(merge.backs$prop)
  # ecdf.res<-1-ecdf.fx(merge.test$prop)
  
  if(all(merge.backs$prop==0|merge.backs$prop==1)|nrow(merge.backs)==0){
    next
  }
  fit_dist <- fitdistrplus::fitdist(merge.backs$prop[merge.backs$prop<1], "beta", method = "mle")
  shapes<-summary(fit_dist)
  
  test.binom<-pbinom(merge.test$N.y-1,merge.test$N.x,
                              shapes$estimate[1]/shapes$estimate[2],
                       lower.tail=FALSE)
  ecdf.fdr<-p.adjust(test.binom,method="fdr")
  
  
  merge.test$fdr<-ecdf.fdr
  
  merge.test$cohort<-chrt
  
  recurrent.test<-rbind(recurrent.test,merge.test)
  
}

write.table(recurrent.test,"/czlab/mleventh/TCGA_phase/X_chrom_deseq/november_freeze/biallelic_recurrence_analysis_purity_new_escapees_express_naive.txt",
            sep='\t',quote=F,row.names=F)

recurrent.dt<-fread("/czlab/mleventh/TCGA_phase/X_chrom_deseq/november_freeze/biallelic_recurrence_analysis_purity_new_escapees_express_naive.txt")


recurrent.dt.sig<-recurrent.dt[recurrent.dt$fdr<0.1&
                                 !recurrent.dt$gene%in%escape$`Gene name`&
                                 !recurrent.dt$gene%in%more.escapees$gene&
                                 recurrent.dt$gene%in%gencode$gene_name[grepl("protein_coding",
                                                                              gencode$V9)],]

merge.deg.sig<-merge(recurrent.dt.sig,sig.xi.up,by.y=c("hgnc_symbol","cohort"),
                 by.x=c("gene","cohort"))
onco.mat<-tidyr::pivot_wider(merge.deg.sig,
                             names_from = gene, 
                             values_from = prop,
                             id_cols=cohort,
                             values_fill = 0
)

dat.mat<-as.matrix(onco.mat[,2:ncol(onco.mat)])
rownames(dat.mat)<-onco.mat$cohort

# breaks<-c(seq(0,1,length.out=50))
# 
# col_fun = circlize::colorRamp2(c(seq(0,0.05,length.out=3),
#                        seq(0.05,1,length.out=47)),
#                      colorRampPalette(c("white","red"))(50))

breaks<-c(seq(0,1,length.out=50))

col_fun = circlize::colorRamp2(c(seq(0,1,length.out=50)),
                     colorRampPalette(c("white","red"))(50))

gencode.recur<-gencode[gencode$gene_name%in%colnames(dat.mat)&
                         gencode$V3%in%c("gene")]

dat.mat.order<-dat.mat[,match(colnames(dat.mat),gencode.recur$gene_name)]

# pdf("/czlab/mleventh/TCGA_phase/X_chrom_deseq/plots/perc_recur_biall_heat_escape_cand.pdf",
#     width=6.9986,height=2.947917)
pdf("/czlab/mleventh/TCGA_phase/X_chrom_deseq/plots/perc_recur_biall_heat_escape_cand_pur_deg.pdf",
    width=2.385417,height=1.822917)
Heatmap(t(dat.mat.order),
        name="percent of\ntumors with\nbiallelic\nexpression",
        row_title = NULL,
        row_gap = unit(1, "mm"),
        cluster_row_slices=FALSE,
        #col=mut_colors,
        heatmap_legend_param = list(
        #   at = c("No escape","XCI erosion","Xi gain",
        #          "Somatic rearrangement","Somatic rearrangement, XCI erosion",
        #          "XCI erosion, Xi gain"),
          labels_gp = gpar(fontsize = 6),
          title_gp = gpar(fontsize = 6, fontface = "bold")
        ),
        #breaks=breaks,
        #col=variant.cols,
        row_names_gp = gpar(fontsize = 6),
        column_names_gp = gpar(fontsize = 6),
        col=col_fun,
        show_row_names = TRUE,
        show_column_names=TRUE,
        column_names_rot = 90,
        cluster_columns = FALSE,
        cluster_rows=FALSE,
        #raster_by_magick=TRUE
)
dev.off()

## longer heat
onco.mat<-tidyr::pivot_wider(recurrent.dt.sig,
                             names_from = gene, 
                             values_from = prop,
                             id_cols=cohort,
                             values_fill = 0
)

dat.mat<-as.matrix(onco.mat[,2:ncol(onco.mat)])
rownames(dat.mat)<-onco.mat$cohort

breaks<-c(seq(0,1,length.out=50))

col_fun = circlize::colorRamp2(c(seq(0,1,length.out=50)),
                               colorRampPalette(c("white","red"))(50))

gencode.recur<-gencode[gencode$gene_name%in%colnames(dat.mat)&
                         gencode$V3%in%c("gene")&!duplicated(gencode$gene_name)]

dat.mat.order<-dat.mat[,match(gencode.recur$gene_name,colnames(dat.mat))]

# pdf("/czlab/mleventh/TCGA_phase/X_chrom_deseq/plots/perc_recur_biall_heat_escape_cand_longer_background.pdf",
#     width=6.6183,height=2.0693)
# pdf("/czlab/mleventh/TCGA_phase/X_chrom_deseq/plots/perc_recur_biall_heat_escape_cand_longer_background.pdf",
#     width=6.6183,height=2.0693)
pdf("/czlab/mleventh/TCGA_phase/X_chrom_deseq/plots/november_freeze/perc_recur_biall_heat_escape_cand_longer_background_naive.pdf",
    width=7.145833,height=2.625000)
# pdf("/czlab/mleventh/TCGA_phase/X_chrom_deseq/plots/perc_recur_biall_heat_escape_cand_pur_deg_long.pdf",
#     width=4.593750,height=2.947917)
p1<-Heatmap(dat.mat.order,
        name="percent of\ntumors with\nbiallelic\nexpression",
        row_title = NULL,
        row_gap = unit(1, "mm"),
        cluster_row_slices=FALSE,
        #col=mut_colors,
        heatmap_legend_param = list(
          #   at = c("No escape","XCI erosion","Xi gain",
          #          "Somatic rearrangement","Somatic rearrangement, XCI erosion",
          #          "XCI erosion, Xi gain"),
          labels_gp = gpar(fontsize = 6),
          title_gp = gpar(fontsize = 6, fontface = "bold")
        ),
        #breaks=breaks,
        #col=variant.cols,
        row_names_gp = gpar(fontsize = 6),
        column_names_gp = gpar(fontsize = 6),
        col=col_fun,
        show_row_names = TRUE,
        show_column_names=TRUE,
        column_names_rot = 90,
        cluster_columns = FALSE,
        cluster_rows=FALSE,
        #raster_by_magick=TRUE
)

draw(p1,padding = unit(c(0, 0, 0, 0), "mm"))
dev.off()

## add barplot annotations

total.genes.sig<-total.genes[total.genes$FDR_1xi1xa<0.1&
                                     total.genes$gene%in%merge.deg.sig$gene&
                               total.genes$cohort%in%merge.deg.sig$cohort,]

## annotate with rearrangement info
complex.samples<-fread("/czlab/mleventh/TCGA_phase/X_chrom_deseq/TCGA_breakpoints/TCGA_CN_verified_breakpoints_chromothripsis_classify_stricter_bp_strandinfo.txt")
complex.samples<-complex.samples[!duplicated(complex.samples$sample_id)]

complex.all.bps<-fread("/czlab/mleventh/TCGA_phase/X_chrom_deseq/TCGA_breakpoints/TCGA_CN_verified_breakpoints_rescue_stricter_bp_strandinfo.txt")
xi.auto<-complex.all.bps[(complex.all.bps$Chromosome%in%c("X")&
                            complex.all.bps$breakpoint_phase%in%c("Xi")&
                           complex.all.bps$chr_rearrange%in%seq(1,22))|
                           (complex.all.bps$chr_rearrange%in%c("X")&
                              complex.all.bps$breakpoint_phase%in%c("Xi")&
                              complex.all.bps$Chromosome%in%seq(1,22)),]
cis.xi<-complex.all.bps[complex.all.bps$Chromosome%in%c("X")&
                          complex.all.bps$chr_rearrange%in%c("X")&
                          complex.all.bps$breakpoint_phase%in%c("Xi")&
                        !complex.all.bps$sample_id%in%xi.auto$sample_id]

total.genes.sig.cplex<-merge(total.genes.sig[,!colnames(total.genes.sig)%in%
                                               c("chromothripsis_status"),with=FALSE],
                             complex.samples[,c("sample_id","chromothripsis_status")],
                             by=c("sample_id"),all.x=TRUE)

all.bp.subset<-complex.all.bps[complex.all.bps$sample_id%in%total.genes.sig.cplex$sample_id]

total.genes.sig.cplex$category<-"XCI erosion"
total.genes.sig.cplex$category[total.genes.sig$sample_id%in%cis.xi$sample_id]<-"Xi-Xi translocation"
total.genes.sig.cplex$category[total.genes.sig$sample_id%in%xi.auto$sample_id]<-"Xi-autosome translocation"
total.genes.sig.cplex$category[grepl("Xi",total.genes.sig$chromothripsis_status)&
                                 !grepl("No",total.genes.sig$chromothripsis_status)]<-"Complex rearrangement"

total.gene.count<-total.genes[,.N,by=c("gene")]
cat.gene.count<-total.genes.sig.cplex[,.N,by=c("category","gene")]

cat.gene.count.merge<-merge(cat.gene.count,total.gene.count,by=c("gene"))
cat.gene.count.merge$perc<-cat.gene.count.merge$N.x/cat.gene.count.merge$N.y

for(sub.gene in unique(cat.gene.count.merge$gene)){
  sub.table<-cat.gene.count.merge[cat.gene.count.merge$gene%in%sub.gene]
  total<-unique(sub.table$N.y)
  tmp.dt<-data.table(gene=sub.gene,category="No escape",N.x=total-sum(sub.table$N.x),
                     N.y=total)
  tmp.dt$perc<-tmp.dt$N.x/tmp.dt$N.y
  
  cat.gene.count.merge<-rbind(cat.gene.count.merge,tmp.dt)
}

total.cohort.count<-total.genes.sig.cplex[,.N,by=c("cohort")]
cat.pat.count<-total.genes.sig.cplex[,.N,by=c("category","cohort")]

cat.pat.count.merge<-merge(cat.pat.count,total.cohort.count,by=c("cohort"))
cat.pat.count.merge$perc<-cat.pat.count.merge$N.x/cat.pat.count.merge$N.y

for(sub.cohort in unique(cat.pat.count.merge$cohort)){
  sub.table<-cat.pat.count.merge[cat.pat.count.merge$cohort%in%c(sub.cohort)]
  total<-unique(sub.table$N.y)
  tmp.dt<-data.table(cohort=sub.cohort,category="No escape",N.x=total-sum(sub.table$N.x),
                     N.y=total)
  tmp.dt$perc<-tmp.dt$N.x/tmp.dt$N.y
  
  cat.pat.count.merge<-rbind(cat.pat.count.merge,tmp.dt)
}

pat.cat.mat<-tidyr::pivot_wider(cat.gene.count.merge,
                                id_cols="category",
                                names_from="gene",values_from="perc",values_fill=0)
cohort.cat.mat<-tidyr::pivot_wider(cat.pat.count.merge,
                                id_cols="category",
                                names_from="cohort",values_from="perc",values_fill=0)


category_colors = c("No escape"="white","XCI erosion"="lightgrey",
                    "Xi-Xi translocation"="#ff7f0e","Xi-autosome translocation"="#d62728",
                    "Complex rearrangement"="#9467bd")

cat.dat.col<-data.matrix(pat.cat.mat[,2:ncol(pat.cat.mat)])
rownames(cat.dat.col)<-pat.cat.mat$category

left_anno = rowAnnotation(
  `Percent\nbiallelic` = anno_barplot(t(cat.dat.col), 
    gp = gpar(fill = category_colors),
    axis_param = list(
      side = "bottom",
      gp = gpar(fontsize = 6)
    ),
    height=unit(0.75, "cm"),
  ),
  #annotation_name_side="left",
  annotation_name_side="bottom",
  annotation_name_rot = 0,
  annotation_name_gp = gpar(fontface = "plain",
                            fontsize=6)
)

cat.dat.row<-data.matrix(cohort.cat.mat[,2:ncol(cohort.cat.mat)])
rownames(cat.dat.row)<-cohort.cat.mat$category
top_anno = HeatmapAnnotation(
  `Percent\nbiallelic` = anno_barplot(
    t(cat.dat.row), 
    axis_param = list(
      side = "left",
      gp = gpar(fontsize = 6),
      labels_rot=90
    ),
    width=unit(0.75, "cm"),
    gp = gpar(fill = category_colors),
  ),
  annotation_name_gp = gpar(fontface = "plain",
                            fontsize=6)
)

pdf("/czlab/mleventh/TCGA_phase/X_chrom_deseq/plots/perc_recur_biall_heat_escape_cand_annotated.pdf",
    width=2.583333,height=2.125000)
h1<-Heatmap(t(dat.mat.order),
        name="percent of\ntumors with\nbiallelic\nexpression",
        row_title = NULL,
        row_gap = unit(1, "mm"),
        row_names_side = "left",
        cluster_row_slices=FALSE,
        #col=mut_colors,
        heatmap_legend_param = list(
          #   at = c("No escape","XCI erosion","Xi gain",
          #          "Somatic rearrangement","Somatic rearrangement, XCI erosion",
          #          "XCI erosion, Xi gain"),
          labels_gp = gpar(fontsize = 6),
          title_gp = gpar(fontsize = 6, fontface = "bold")
        ),
        #breaks=breaks,
        #col=variant.cols,
        row_names_gp = gpar(fontsize = 6),
        column_names_gp = gpar(fontsize = 6),
        top_annotation=top_anno,
        left_annotation=left_anno,
        col=col_fun,
        show_row_names = TRUE,
        show_column_names=TRUE,
        column_names_rot = 90,
        cluster_columns = FALSE,
        cluster_rows=FALSE,
        #raster_by_magick=TRUE
)

bar_legend = Legend(
  title = "Bar Categories", 
  labels = names(category_colors), 
  legend_gp = gpar(fill = category_colors)
)


draw(h1, heatmap_legend_list = list(bar_legend))
dev.off()
## sample level matrix
onco.mat<-tidyr::pivot_wider(total.genes.sig.cplex[,c("sample_id","cohort","category","gene")],
                             names_from = sample_id, 
                             id_cols=gene,
                             values_from = category,
                             values_fn = function(x) paste(sort(x), collapse = ", "),
                             values_fill = "No escape"
)

variant.cols<-c("No escape"="white","XCI erosion"="lightgrey",
                "Xi-Xi translocation"="#ff7f0e","Xi-autosome translocation"="#d62728",
                "Complex rearrangement"="#9467bd")

dat.mat<-as.matrix(onco.mat[,2:ncol(onco.mat)])
rownames(dat.mat)<-onco.mat$gene

pdf("/czlab/mleventh/TCGA_phase/X_chrom_deseq/plots/Oncogene_escape_lenient_revise.pdf",
    width=4.062500,height=2.239583)
Heatmap(dat.mat,
        name="escape mechanism",
        row_title = NULL,
        row_gap = unit(1, "mm"),
        cluster_row_slices=FALSE,
        #col=mut_colors,
        heatmap_legend_param = list(
          at = c("No escape","XCI erosion","Xi-Xi translocation",
                 "Xi-autosome translocation","Complex rearrangement"),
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
dev.off()
