library(data.table)
library(ggplot2)
library(ComplexHeatmap)
library(circlize)
library(glue)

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

hypergeom_test<-function(x,m,n,k){
  # x: number of successes
  # m: number of successes in population
  # n: size of population
  # k: number of draws
  return(1-phyper(x-1,m,n-m,k))
}

## count number of aneuploidies per cohort and aggregate
autosome.order<-c("1p","1q","2p","2q","3p","3q","4p","4q","5p","5q",
                  "6p","6q","7p","7q","8p","8q","9p","9q",
                  "10p","10q","11p","11q","12p","12q","13q","14q","15q",
                  "16p","16q","17p","17q","18p","18q","19p","19q",
                  "20p","20q","21q","22q","PAR1","PAR2")

## plot heatmap
merge.table<-fread("/czlab/mleventh/TCGA_phase/X_chrom_deseq/recover/arm_aneu_scores_xaiy.txt")

# ## use median CNs by cohort to cluster cohorts
median.cns<-merge.table[,lapply(.SD,mean,na.rm=TRUE),by=c("cohort"),
                        .SDcols=c(autosome.order[!autosome.order%in%c("PAR1","PAR2")],
                                  "Xap","Xaq")]

clust.median<-hclust(amap::Dist(median.cns[,2:ncol(median.cns)],method="pearson"),
                     method="average")

cohort.levels<-median.cns$cohort[clust.median$order]

## hierarchically cluster within cohorts based on autosomes
merge.table.copy<-merge.table
merge.table<-data.table()
for(chrt in cohort.levels){
  tmp.table<-merge.table.copy[merge.table.copy$cohort%in%c(chrt),]
  merge.table<-rbind(merge.table,tmp.table)
}

data_list <- split(merge.table[, colnames(merge.table)%in%
                                 c(autosome.order,"Xap","Xaq"),
                               with=FALSE], 
                   merge.table$cohort)

cl_results <- lapply(data_list, function(x) {
  d <- dist(scale(x))
  hclust(d, method = "complete")
})

## apply hc order to cohorts
plot.mat<-data.table()
for(chrt in unique(merge.table$cohort)){
  tmp.table<-merge.table[merge.table$cohort%in%c(chrt),]
  tmp.order<-tmp.table[cl_results[[chrt]]$order,]
  
  plot.mat<-rbind(plot.mat,tmp.order)
}

plot.mat.order<-t(plot.mat[,!colnames(plot.mat)%in%c("sample_id","cohort","sex",
                                                     "aneuploidy_score","PAR1","PAR2"),
                           with=FALSE])

tcga.colors<-fread("ref/TCGA_hex.tsv")
tcga.colors$`Study Abbreviation`[tcga.colors$`Study Abbreviation`%in%c("COAD")]<-"CRC"

color.vec<-c()
for(i in 1:nrow(plot.mat)){
  color.vec<-c(color.vec,tcga.colors$`Hex Colors`[tcga.colors$`Study Abbreviation`%in%
                                                    plot.mat$cohort[i]])
  names(color.vec)[i]<-plot.mat$cohort[i]
}

anno.df<-data.frame(Tumor = plot.mat$cohort)
anno_col_fun = list(Tumor = color.vec)

## repeat but annotate with sex
#anno.df<-data.frame(Sex = plot.mat$sex)
anno.df<-data.frame(Tumor = plot.mat$cohort,
                    Sex = plot.mat$sex)
anno_col_fun = list(Tumor = color.vec,
                    Sex = c("male" = "lightblue", "female" = "lightpink"))

col.condition<-data.frame(factor(plot.mat$cohort,
                                       levels=unique(plot.mat$cohort)))
# col.condition<-data.frame(factor(rownames(plot.mat.order)))

col_fun = colorRamp2(c(seq(-1,0,length.out=ceiling(51/2)+1),
                       seq(0,1,
                           length.out=floor(51/2))),
                     colorRampPalette(c("blue","white","red"))(52))

row_ha <- HeatmapAnnotation(df=anno.df,
                            col = anno_col_fun,which="column",
                            annotation_name_gp=gpar(fontsize=6),
                            annotation_legend_param = list(
                              title_gp = gpar(fontsize = 6,
                                              fontface = "bold"), 
                              labels_gp = gpar(fontsize = 6),
                              ncol=6
                            ),height = unit(6, "mm"),
                            simple_anno_size_adjust = TRUE)

pdf("plots/all_tumor_all_chrom_heatmap_recover_hclust_sex_anno_hc_tumor_order.pdf",
    width=8.28125,height=4)
p1<-Heatmap(plot.mat.order,
            name="Copy number status",
            #cluster_rows = armclust,
            cluster_columns = FALSE,
            row_split = seq(1,nrow(plot.mat.order)),
            #column_split=col.condition,
            row_gap = unit(0, "mm"), # Adjust gap size
            column_gap = unit(0, "mm"), # Adjust gap size
            border = TRUE,
            row_title = NULL,
            column_title_gp = gpar(fontsize = 6,column_title_rot = 45),
            heatmap_legend_param = list(labels_gp = gpar(fontsize = 6),
                                        titles_gp = gpar(fontsize=6),
                                        title_gp = gpar(fontsize=6,fontface="bold"),
                                        color_bar = "discrete", 
                                        at = c(NA, -1, 0, 1), 
                                        labels = c("N/A","Loss", "None", "Gain")),
            row_names_gp = gpar(fontsize = 6),
            column_names_gp = gpar(fontsize = 6),
            column_names_centered = TRUE,
            #breaks=breaks,
            #color=cols,
            col=col_fun,
            top_annotation=row_ha,
            show_row_names = TRUE,
            show_column_names=FALSE,
            column_names_rot = 0,
            cluster_rows = FALSE,
            use_raster=TRUE,raster_quality=5
            #cluster_columns = FALSE
)

draw(p1, annotation_legend_side = "right")
dev.off()

## concatenate cohorts
chrom.cols<-c("1p","1q","2p","2q","3p","3q","4p","4q","5p","5q",
                  "6p","6q","7p","7q","8p","8q","9p","9q",
                  "10p","10q","11p","11q","12p","12q","13q","14q","15q",
                  "16p","16q","17p","17q","18p","18q","19p","19q",
                  "20p","20q","21q","22q","Xap","Xaq","Xip","Xiq","Yp","Yq")
plot.mat.avg<-plot.mat[,lapply(.SD,mean,na.rm=TRUE),by=c("cohort","sex"),.SDcols = chrom.cols]
plot.mat.fem<-data.matrix(plot.mat.avg[plot.mat.avg$sex%in%c("female"),!colnames(plot.mat.avg)%in%c("sample_id","cohort","sex",
                                                     "aneuploidy_score","PAR1","PAR2","Yp","Yq"),
                           with=FALSE])
rownames(plot.mat.fem)<-plot.mat.avg$cohort[plot.mat.avg$sex%in%c("female")]

plot.mat.male<-data.matrix(plot.mat.avg[plot.mat.avg$sex%in%c("male"),!colnames(plot.mat.avg)%in%c("sample_id","cohort","sex",
                                                                                          "aneuploidy_score","PAR1","PAR2",
                                                                                          "Xip","Xiq"),
                             with=FALSE])

rownames(plot.mat.male)<-plot.mat.avg$cohort[plot.mat.avg$sex%in%c("male")]

## female
sort.order<-rownames(plot.mat.fem)[order(rownames(plot.mat.fem))]
sort.order.new<-c(sort.order[!sort.order%in%c("BRCA","OV","CESC","UCEC","UCS")],
                  c("BRCA","CESC","OV","UCEC","UCS"))

plot.mat.fem.resort<-plot.mat.fem[match(sort.order.new,rownames(plot.mat.fem)),]
rownames(plot.mat.fem.resort)<-sort.order.new
tgt.width<-8.3492

pdf("plots/all_tumor_all_chrom_heatmap_recover_hclust_sex_anno_hc_tumor_order_female.pdf",
    width=tgt.width/2,height=2.687500)
p1<-Heatmap(plot.mat.fem.resort,
            name="Average\ncopy\nnumber",
            #cluster_rows = armclust,
            cluster_columns = FALSE,
            row_split = seq(1,nrow(plot.mat.fem.resort)),
            #column_split=col.condition,
            #row_gap = unit(0, "mm"), # Adjust gap size
            row_gap=unit(c(rep(1,23),3,3,rep(1,4)),"mm"),
            column_gap = unit(0, "mm"), # Adjust gap size
            border = FALSE,
            row_title = NULL,
            column_title_gp = gpar(fontsize = 6,column_title_rot = 0),
            heatmap_legend_param = list(labels_gp = gpar(fontsize = 6),
                                        titles_gp = gpar(fontsize=6),
                                        title_gp = gpar(fontsize=6,fontface="bold")),
            row_names_gp = gpar(fontsize = 6),
            column_names_gp = gpar(fontsize = 6),
            column_names_centered = TRUE,
            #breaks=breaks,
            #color=cols,
            col=col_fun,
            #top_annotation=row_ha,
            show_row_names = TRUE,
            show_column_names=TRUE,
            column_names_rot = 0,
            cluster_rows = FALSE,
            use_raster=TRUE,raster_quality=5
            #cluster_columns = FALSE
)

draw(p1, annotation_legend_side = "right")
dev.off()

row_height_mm = grid::convertY(ComplexHeatmap:::height(draw(p1)), "in", 
                               valueOnly = TRUE) / nrow(plot.mat.fem.resort)
row_height_mm

## male
sort.order<-rownames(plot.mat.male)[order(rownames(plot.mat.male))]
sort.order.new<-c(sort.order[!sort.order%in%c("BRCA","PRAD","TGCT")],
                  c("BRCA","PRAD","TGCT"))

plot.mat.male.resort<-plot.mat.male[match(sort.order.new,rownames(plot.mat.male)),]
rownames(plot.mat.male.resort)<-sort.order.new

pdf("plots/all_tumor_all_chrom_heatmap_recover_hclust_sex_anno_hc_tumor_order_male.pdf",
    width=tgt.width/2,height=2.687500)
hrow.height<-0.09267241
p1<-Heatmap(plot.mat.male.resort,
            name="Average\ncopy\nnumber",
            #cluster_rows = armclust,
            cluster_columns = FALSE,
            row_split = seq(1,nrow(plot.mat.male.resort)),
            #column_split=col.condition,
            #row_gap = unit(0, "mm"), # Adjust gap size
            row_gap=unit(c(rep(1,23),3,3,rep(1,2)),"mm"),
            column_gap = unit(0, "mm"), # Adjust gap size
            border = FALSE,
            row_title = NULL,
            column_title_gp = gpar(fontsize = 6,column_title_rot = 0),
            heatmap_legend_param = list(labels_gp = gpar(fontsize = 6),
                                        titles_gp = gpar(fontsize=6),
                                        title_gp = gpar(fontsize=6,fontface="bold")),
            row_names_gp = gpar(fontsize = 6),
            column_names_gp = gpar(fontsize = 6),
            column_names_centered = TRUE,
            #breaks=breaks,
            #color=cols,
            col=col_fun,
            #top_annotation=row_ha,
            show_row_names = TRUE,
            show_column_names=TRUE,
            column_names_rot = 0,
            cluster_rows = FALSE,
            use_raster=TRUE,raster_quality=5
            #cluster_columns = FALSE
)

draw(p1, annotation_legend_side = "right")
dev.off()

