library(data.table)
library(ggplot2)
library(patchwork)
library(rtracklayer)
library(TrackPlotR)

pack_intervals <- function(df, padding = 10) {
  df <- df[order(start, end)]
  row_ends <- numeric(0)
  rows <- integer(nrow(df))
  
  for (i in seq_len(nrow(df))) {
    # Find the first row where the previous feature ended before the current start (+ padding)
    available <- which(row_ends + padding < df$start[i])
    if (length(available) > 0) {
      r <- available[1]
      row_ends[r] <- df$end[i]
    } else {
      r <- length(row_ends) + 1
      row_ends[r] <- df$end[i]
    }
    rows[i] <- r
  }
  df$row <- rows
  return(df)
}

gencode<-fread("/czdata/References/GRCh38/gencode/gencode.v25.annotation.gtf")

colnames(gencode)[c(1,4,5)]<-c("chr","start","end")
gencode$gene_name<-gsub(
  'gene_name \\\"|\\"',"",
  stringr::str_extract(gencode$V9,
                       'gene_name \\"[0-9A-Za-z-\\.]+'))
#gencode$chr<-gsub("chr","",gencode$chr)

gencode.exon<-gencode[gencode$chr%in%c("chrX"),]

escapees<-fread("/czdata/mleventh/X_escapee_dir/X_escape_genes_and_regions.txt")
escape<-escapees[escapees$`Reported XCI status`%in%c("Escape"),]

gencode.synonyms<-fread("ref/gencode_gene_synonyms.txt")

gencode.syn.escape<-gencode.synonyms[gencode.synonyms$`Gene Synonym`%in%escape$`Gene name`]

escape<-merge(escape,gencode.syn.escape,by.x=c("Gene name"),
              by.y=c("Gene Synonym"),all.x=TRUE)

escape$`Gene name`[!is.na(escape$`Gene name.y`)]<-escape$`Gene name.y`[!is.na(escape$`Gene name.y`)]

neo.escape<-fread("/czlab/taiqi/refine_pipline/gene_specific_comparison_summary.csv")

neo.escape<-neo.escape[!neo.escape$gene%in%escape$`Gene name`]

neo.escape.coord<-merge(neo.escape,gencode.exon[gencode.exon$V3%in%c("gene"),
                                                c("chr","start","end","gene_name")],
                        by.x=c("gene"),by.y=c("gene_name"))
cytobands<-fread("/czdata/References/GRCh38/gBands.hg38.head.txt")
cytobands.sub<-cytobands[cytobands$chr%in%c("chrX")]
cytobands.sub$start_mb<-cytobands.sub$start/1e6
cytobands.sub$end_mb<-cytobands.sub$end/1e6

neo.escape.coord$midpoint<-(neo.escape.coord$start/1e6+neo.escape.coord$end/1e6)/2

copy.escape<-neo.escape.coord[, .(cohort = unlist(strsplit(cohorts, ",", fixed = TRUE))), 
                 by = setdiff(names(neo.escape.coord), "tags")]
copy.escape.copy<-copy.escape

copy.escape.copy$start<-copy.escape.copy$start/1e6
copy.escape.copy$end<-copy.escape.copy$end/1e6

copy.pack<-pack_intervals(copy.escape.copy)
## write custom track for UCSC
write.table(neo.escape.coord[,c("chr","start","end","gene")],
            "/czdata/mleventh/X_escapee_dir/neo_tracks.txt",
            sep="\t",quote=F,row.names=F)

write.table(copy.escape[,c("chr","start","end","cohort")],
            "/czdata/mleventh/X_escapee_dir/cohort_tracks.txt",
            sep="\t",quote=F,row.names=F)

neo.escape.copy<-neo.escape.coord
neo.escape.copy$start<-neo.escape.coord$start/1e6
neo.escape.copy$end<-neo.escape.coord$end/1e6
escape.coord.pack<-pack_intervals(neo.escape.copy)
p1<-ggplot(neo.escape.coord,aes(x=midpoint,
                                y=n_cohorts))+
  geom_segment( aes(x=midpoint, xend=midpoint, 
                                                        y=0, yend=n_cohorts))+
  geom_point(stat="identity")+
  theme_classic()+
  #facet_wrap(~group)+
  theme(axis.line.x=element_blank(),axis.text.x=element_blank(),
        axis.ticks.x=element_blank(),
        axis.text.y=element_text(size=6,color="black"),
        axis.title=element_text(size=6,color="black"),
        legend.text=element_text(size=6,
                                 margin = margin(l = 0,
                                                 t = 0,
                                                 b = 0)),
        legend.title=element_text(size=6),
        strip.text=element_text(size=6),
        strip.background = element_blank())+
  xlab('')+
  ylab('number of cohorts')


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
  scale_x_continuous(breaks = seq(0, max(cytobands.sub$end),
                                  by = 10e6)/10e5,
                     oob = scales::oob_squish,
                     limits = c(0,max(cytobands.sub$end/10e5)))

(p1/p3) + plot_layout(heights = c(1,0.1))

p1<-ggplot(escape.coord.pack)+
  geom_rect(
    aes(xmin = start, xmax = end, ymin = row - 0.3, ymax = row + 0.3,
        fill = n_cohorts,color = n_cohorts)
  )+
  geom_text(
    aes(x = start - 2/.pt, y = row, label = gene),
    hjust = 1, size = 6/.pt, color = "black"
  ) +
  scale_fill_continuous(name="tissues\nwith\nescape",
                        low="#FFCCCC",high="red",
                        breaks = seq(1,14,by=3),       
                        guide = guide_colorbar(
                          barwidth = 0.5
                        ))+
  scale_color_continuous(name="tissues\nwith\nescape",
                         low="#FFCCCC",high="red",
                         breaks = seq(1,14,by=3),       
                         guide = guide_colorbar(
                           barwidth = 0.5
                         ))+
  # Invert Y-axis so row 1 is at the top, just like UCSC
  scale_y_reverse() +
  # Expand X-axis on the left so the first label isn't clipped
  #scale_x_continuous(expand = expansion(mult = c(0.15, 0.05))) +
  theme_classic()+
  #facet_wrap(~group)+
  theme(axis.line.x=element_blank(),axis.text.x=element_blank(),
        axis.ticks.x=element_blank(),
        axis.text.y=element_blank(),
        axis.ticks.y=element_blank(),
        axis.line.y=element_blank(),
        axis.ticks.length = unit(0, "pt"),
        axis.title=element_text(size=6,color="black"),
        legend.text=element_text(size=6,
                                 margin = margin(l = 0,
                                                 t = 0,
                                                 b = 0)),
        plot.margin = margin(0, 0, 0, 0, "pt"),
        legend.title=element_text(size=6),
        strip.text=element_text(size=6),
        strip.background = element_blank())+
  xlab('')+
  ylab('')

escape.coord.pack$cohort_label<-gsub(", ",",\n",escape.coord.pack$cohorts)
p2<-ggplot(escape.coord.pack)+
  geom_rect(
    aes(xmin = start, xmax = end, ymin = row - 0.3, ymax = row + 0.3),
    fill = "black", color = "black"
  )+
  geom_text(
    aes(x = start - 2/.pt, y = row, label = cohort_label),
    hjust = 1, size = 6/.pt, color = "black"
  ) +
  # Invert Y-axis so row 1 is at the top, just like UCSC
  scale_y_reverse() +
  # Expand X-axis on the left so the first label isn't clipped
  #scale_x_continuous(expand = expansion(mult = c(0.15, 0.05))) +
  theme_classic()+
  #facet_wrap(~group)+
  theme(axis.line.x=element_blank(),axis.text.x=element_blank(),
        axis.ticks.x=element_blank(),
        axis.text.y=element_blank(),
        axis.ticks.y=element_blank(),
        axis.line.y=element_blank(),
        axis.ticks.length = unit(0, "pt"),
        axis.title=element_text(size=6,color="black"),
        legend.text=element_text(size=6,
                                 margin = margin(l = 0,
                                                 t = 0,
                                                 b = 0)),
        plot.margin = margin(0, 0, 0, 0, "pt"),
        legend.title=element_text(size=6),
        strip.text=element_text(size=6),
        strip.background = element_blank())+
  xlab('')+
  ylab('')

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
        axis.ticks.length = unit(0, "pt"),
        plot.margin = margin(0, 0, 0, 0, "pt"),
        strip.background = element_blank(),
        axis.line.y=element_blank(),
        axis.ticks=element_blank())+
  ylab('')+
  xlab('Position (MB)')+
  scale_x_continuous(breaks = seq(0, max(cytobands.sub$end),
                                  by = 10e6)/10e5,
                     oob = scales::oob_squish,
                     limits = c(0,max(cytobands.sub$end/10e5)))

#(p1/p2/p3) + plot_layout(heights = c(0.25,0.25,0.01))&theme(plot.margin = margin(0, 0, 0, 0, "pt"))
(p1/p3) + plot_layout(heights = c(0.25,0.01))&theme(plot.margin = margin(0, 0, 0, 0, "pt"))
ggsave("x_escapee_plots/escapees_full_stack.pdf",width=7.208333,height=6.197917)
ggsave("x_escapee_plots/escapees_full_stack.png",width=7.208333,height=6.197917)

p1
ggsave("x_escapee_plots/escapees.pdf",width=7.208333,height=1.354167)
ggsave("x_escapee_plots/escapees.png",width=7.208333,height=1.354167)

p2
ggsave("x_escapee_plots/cohorts.pdf",width=7.208333,height=3.531250)
ggsave("x_escapee_plots/cohorts.png",width=7.208333,height=3.531250)

ggplot(cytobands.sub)+geom_rect(data=cytobands.sub,aes(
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
        axis.ticks.length = unit(0, "pt"),
        plot.margin = margin(0, 0, 0, 0, "pt"),
        strip.background = element_blank(),
        axis.line.y=element_blank(),
        axis.ticks=element_blank())+
  ylab('')+
  xlab('Position (MB)')+
  scale_x_continuous(breaks = seq(0, max(cytobands.sub$end),
                                  by = 10e6)/10e5,
                     oob = scales::oob_squish,
                     limits = c(0,max(cytobands.sub$end/10e5)))
ggsave("x_escapee_plots/cytoband.pdf",width=7.208333)
ggsave("x_escapee_plots/cytoband.png",width=7.208333)

## plot heatmap by penetrance
copy.escape$value<-1
copy.escape$cohort_label<-gsub(" ","",copy.escape$cohort)
copy.mat<-tidyr::pivot_wider(copy.escape[copy.escape$gene%in%gencode$gene_name[grepl("protein_coding",
                                                                         gencode$V9)]],
                                       names_from = gene, 
                                       values_from = value,
                                       id_cols=cohort_label,
                                       values_fill = 0
)

dat.mat<-as.matrix(copy.mat[,2:ncol(copy.mat)])
rownames(dat.mat)<-copy.mat$cohort_label

breaks<-c(seq(0,1,length.out=50))

col_fun = circlize::colorRamp2(c(seq(0,1,length.out=50)),
                               colorRampPalette(c("white","red"))(50))

neo.prot<-neo.escape[neo.escape$gene%in%colnames(dat.mat)]
cohort.order<-unique(neo.prot$gene[order(-neo.prot$n_cohorts)])

dat.mat.order<-dat.mat[,match(cohort.order,colnames(dat.mat))]

order.sums<-colSums(dat.mat)

dat.mat.order<-dat.mat[,order(-unlist(order.sums))]

included.rows<-rownames(dat.mat.order[rowSums(dat.mat.order[,colnames(dat.mat.order)%in%names(order.sums)[order.sums>1]])>0,])

# pdf("/czlab/mleventh/TCGA_phase/X_chrom_deseq/plots/perc_recur_biall_heat_escape_cand_longer_background.pdf",
#     width=6.6183,height=2.0693)
# pdf("/czlab/mleventh/TCGA_phase/X_chrom_deseq/plots/perc_recur_biall_heat_escape_cand_longer_background.pdf",
#     width=6.6183,height=2.0693)
pdf("/czlab/mleventh/TCGA_phase/X_chrom_deseq/plots/november_freeze/perc_recur_biall_heat_escape_cand_longer_background_naive_penetrant.pdf",
    width=7.145833,height=2.010417)
# pdf("/czlab/mleventh/TCGA_phase/X_chrom_deseq/plots/perc_recur_biall_heat_escape_cand_pur_deg_long.pdf",
#     width=4.593750,height=2.947917)
p1<-Heatmap(dat.mat.order[rownames(dat.mat.order)%in%included.rows,
                          colnames(dat.mat.order)%in%names(order.sums)[order.sums>1]],
            name="escape",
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
            show_row_dend = FALSE,
            show_column_dend = FALSE,
            col=col_fun,
            show_row_names = TRUE,
            show_column_names=TRUE,
            column_names_rot = 90,
            cluster_columns = TRUE,
            cluster_rows=TRUE,
            #raster_by_magick=TRUE
)

draw(p1,padding = unit(c(0, 0, 0, 0), "mm"))
dev.off()

included.rows<-rownames(dat.mat.order[rowSums(dat.mat.order[,colnames(
  dat.mat.order)%in%names(order.sums)[order.sums==1]])>0,])

pdf("/czlab/mleventh/TCGA_phase/X_chrom_deseq/plots/november_freeze/perc_recur_biall_heat_escape_cand_longer_background_naive_one_off.pdf",
    width=7.145833,height=1.708333)
# pdf("/czlab/mleventh/TCGA_phase/X_chrom_deseq/plots/perc_recur_biall_heat_escape_cand_pur_deg_long.pdf",
#     width=4.593750,height=2.947917)
p1<-Heatmap(dat.mat.order[rownames(dat.mat.order)%in%included.rows,
                          colnames(dat.mat.order)%in%names(order.sums[order.sums==1])],
            name="escape",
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
            show_row_dend = FALSE,
            show_column_dend = FALSE,
            col=col_fun,
            show_row_names = TRUE,
            show_column_names=TRUE,
            column_names_rot = 90,
            cluster_columns = TRUE,
            cluster_rows=TRUE,
            #raster_by_magick=TRUE
)

draw(p1,padding = unit(c(0, 0, 0, 0), "mm"))
dev.off()

## what about upset plot penetrance?
cohort.list<-list()
for(gen in unique(copy.escape$cohort)){
  cohort.list[[gen]]<-copy.escape$gene[copy.escape$cohort%in%c(gen)]
}

m3 = make_comb_mat(cohort.list)
prot.comb.size<-comb_size(make_comb_mat(cohort.list))

mat.order<-m3[prot.comb.size>=2]

mat.order.sums<-rowSums(mat.order)

# pdf("/czlab/mleventh/TCGA_phase/X_chrom_deseq/plots/escapee_rearrange_set_revise_rt_nov_update.pdf",
#     width=3.260417,height=4.239583)
# pdf("/czlab/mleventh/TCGA_phase/X_chrom_deseq/plots/escapee_rearrange_set_revise_rt_nov_update.pdf",
#     width=3.572917,height=3.364583)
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
# dev.off()

comb_labels <- sapply(comb_name(mat.order), function(nm) {
  paste(extract_comb(mat.order, nm), collapse = "\n") # Use ", " for horizontal text
})

# 4. Draw the UpSet plot with extra y-axis headroom for the labels
ht <- UpSet(
  mat.order,
  top_annotation = upset_top_annotation(
    mat.order,
    #ylim = c(0, max(prot.comb.size) * 1.6),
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
                                              width=unit(0.25,"in"))# Increase multiplier if lists are long
  )
)
ht <- draw(ht)

## check gistic result for recurrent deletion of STAG2 or amplification of BTK
cohort.list<-unique(gsub(" ","",copy.escape$cohort[copy.escape$gene%in%c("BTK")]))

btk.list<-data.table()
for(chrt in cohort.list){
  print(chrt)
  if(file.exists(paste0("TCGA_phase/",chrt,
                        "/gistic/gistic_outs/Xi/review/recover/november_freeze/",
                        chrt,".broad.ta_05.td_1.brlen_0.5.conf_75.amp_genes.conf_75.txt"))){
    amp.genes<-fread(paste0("TCGA_phase/",chrt,
                            "/gistic/gistic_outs/Xi/review/recover/november_freeze/",
                            chrt,".broad.ta_05.td_1.brlen_0.5.conf_75.amp_genes.conf_75.txt"))
    
    colnames(amp.genes)<-unlist(amp.genes[1,])
    
    x.amp.genes<-unlist(amp.genes[,grep("X",colnames(amp.genes)),with=FALSE])
    print(x.amp.genes[x.amp.genes!=""])
    
    if("BTK"%in%x.amp.genes){
      tmp.table<-data.table(cohort=chrt)
      btk.list<-rbind(tmp.table,btk.list)
    }
  }
}
    
  
stag2.list<-data.table()
cohort.list<-unique(gsub(" ","",copy.escape$cohort[copy.escape$gene%in%c("STAG2")]))
for(chrt in cohort.list){
  print(chrt)
  if(file.exists(paste0("TCGA_phase/",chrt,
                        "/gistic/gistic_outs/Xi/review/recover/november_freeze/",
                        chrt,".broad.ta_05.td_1.brlen_0.5.conf_75.del_genes.conf_75.txt"))){
    amp.genes<-fread(paste0("TCGA_phase/",chrt,
                            "/gistic/gistic_outs/Xi/review/recover/november_freeze/",
                            chrt,".broad.ta_05.td_1.brlen_0.5.conf_75.del_genes.conf_75.txt"))
    
    colnames(amp.genes)<-unlist(amp.genes[1,])
    
    x.amp.genes<-unlist(amp.genes[,grep("X",colnames(amp.genes)),with=FALSE])
    print(x.amp.genes)
    
    if("STAG2"%in%x.amp.genes){
      tmp.table<-data.table(cohort=chrt)
      stag2.list<-rbind(tmp.table,stag2.list)
    }
  }
}
