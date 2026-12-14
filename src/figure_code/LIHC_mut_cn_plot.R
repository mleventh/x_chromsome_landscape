library(data.table)
library(ComplexHeatmap)
library(circlize)
library(RColorBrewer)
library(ggplot2)
library(openxlsx)

hypergeom_test<-function(x,m,n,k){
  # x: number of successes
  # m: number of successes in population
  # n: size of population
  # k: number of draws
  return(1-phyper(x-1,m,n-m,k))
}

chrt<-"LIHC"
cgc.ref<-openxlsx::read.xlsx("CGC_ref/TCGA_manuscript_significant_genes_v2.xlsx")

cgc.lihc<-cgc.ref[cgc.ref$LICH==1|cgc.ref$PCA_LIHC==1,]

annotation.table<-fread(
  "/czlab/mleventh/TCGA_phase/X_chrom_deseq/X_count_table_all_cohort_matrix_OV_review_purity_mets.txt")

annotation.lihc<-annotation.table[annotation.table$cohort%in%c("LIHC"),]

lihc.snv<-fread(paste0("/czdata/mleventh/TCGA_phase/somatic_mafs/",
                            tolower(chrt),"_freeze_01_30_2026.PM.tsv"))

driver.mut<-lihc.snv[lihc.snv$Hugo_Symbol%in%cgc.lihc$Gene,]

driver.mat<-data.table()

variant.hierarchy<-c("Frame_Shift_Ins","Frame_Shift_Del","Splice_Site",
                     "Nonsense_Mutation","In_Frame_Del","In_Frame_Ins",
                     "START_CODON_SNP","Missense_Mutation","RNA","3'UTR",
                     "5'UTR","5'Flank","Intron","Silent")
variant.cols<-c("Frame_Shift_Ins"="#ef8838","Frame_Shift_Del"="#ef8838",
                "Splice_Site"="#924da1","Nonsense_Mutation"="#861f18",
                "In_Frame_Del"="#fdf962","In_Frame_Ins"="#fdf962",
                "START_CODON_SNP"="#985c35","Missense_Mutation"="#3c608d",
                "RNA"="#c9554d","3'UTR"="#1e1b6a","5'UTR"="#718936",
                "5'Flank"="#ab762e","Intron"="#5dc871","Silent"="#6aab54")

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

# driver.mat.comp<-tidyr::pivot_wider(driver.mut,
#                                names_from = Tumor_Sample_Barcode,
#                                id_cols = Hugo_Symbol,
#                                values_from = Variant_Classification,
#                                values_fn = function(x) paste(x,collapse=","),
#                                values_fill = NA)

#categories<-unique(unlist(driver.mat[,2:ncol(driver.mat),with=FALSE]))

# driver.mat<-table(driver.mut$Hugo_Symbol,driver.mut$Tumor_Sample_Barcode)
# driver.mat[driver.mat>1]<-1

x.gain.mat<-as.data.table(t(annotation.lihc[annotation.lihc$sample%in%
                                              driver.mut$Tumor_Sample_Barcode,
                                            c("Arm-level Xa gain","sample"),
                                            with=FALSE]))

colnames(x.gain.mat)<-unlist(x.gain.mat[2,])

tmp.match<-x.gain.mat[1,match(colnames(driver.mat)[2:ncol(driver.mat)],
                               colnames(x.gain.mat)),
                       with=FALSE]

x.gain.match<-data.matrix(t(as.numeric(tmp.match)))
rownames(x.gain.match)<-"Xa arm gain"
colnames(x.gain.match)<-colnames(tmp.match)

## annotate for sex
participant<-fread("TCGA_terra_metadata/LIHC_participant.tsv")
part.sub<-participant[participant$submitter_id%in%gsub("-[0-9A-Z]+$",
                                                       "",
                                              driver.mut$Tumor_Sample_Barcode),]

part.sub.match<-part.sub[match(gsub("-[0-9A-Z]+$",
                                    "",
                                    colnames(driver.mat)[2:ncol(driver.mat)]),
                               part.sub$submitter_id),]

part.sub.mat<-t(part.sub.match[,"gender",with=FALSE])
colnames(part.sub.mat)<-colnames(driver.mat)[2:ncol(driver.mat)]
rownames(part.sub.mat)<-"sex"

comut.mat<-data.matrix(rbind(x.gain.match,driver.mat[,2:ncol(driver.mat)],
                             part.sub.mat))


driver.matrix<-as.matrix(driver.mat[,2:ncol(driver.mat)])
rownames(driver.matrix)<-driver.mat$Hugo_Symbol

## annotate for cirrhosis, Hep B, Hep C
hep.ref<-fread("LIHC_ref/lihc_clin_meta.txt")
hep.dat<-data.table(sample=colnames(x.gain.match))
hep.merge<-merge(hep.dat,hep.ref[,c("Barcode",
                                    "HBV_consensus","HCV_consensus")],
                 by.x="sample",by.y="Barcode",all.x=TRUE)
hep.mat<-t(hep.merge[,c("HBV_consensus","HCV_consensus"),with=FALSE])
rownames(hep.mat)<-c("Hepatitis B","Hepatitis C")
colnames(hep.mat)<-hep.merge$sample
hep.mat<-hep.mat[,match(colnames(x.gain.match),
                        colnames(hep.mat))]


## molecular subtype
ellrott.anno<-fread("TCGA_subtypes/ellrott_molecular_subtypes_annotated.txt")
ellrott.anno$SUBTYPE<-ellrott.anno$Cluster_name
sub.dat<-data.table(sample=gsub("-[0-9A-Z]+$","",colnames(x.gain.match)))
sub.merge<-merge(sub.dat,ellrott.anno,by.x="sample",by.y="sample_id",
                 all.x=TRUE)
sub.merge$SUBTYPE[is.na(sub.merge$SUBTYPE)]<-"Not available"
subtype.mat<-t(sub.merge[,c("SUBTYPE"),with=FALSE])
colnames(subtype.mat)<-sub.merge$sample
subtype.match<-matrix(subtype.mat[,match(gsub("-[0-9A-Z]+$","",colnames(x.gain.match)),
                                  colnames(subtype.mat))],nrow=1)

ov.pur.ploid<-fread(glue(
  "/czdata/mleventh/TCGA_terra_metadata/abs_review/{chrt}_review.tsv"))

if(c("abs2_manual_review_ploidy")%in%colnames(ov.pur.ploid)){
  ov.pur.ploid$abs2_ploidy_WGS<-as.numeric(ov.pur.ploid$abs2_manual_review_ploidy)
  ov.pur.ploid$abs2_purity_WGS<-as.numeric(ov.pur.ploid$abs2_manual_review_purity)
}

ov.pur.ploid<-ov.pur.ploid[!duplicated(ov.pur.ploid$tumor_submitter_id)]

ov.pur.ploid$WGD<-"No WGD"
ov.pur.ploid$WGD[ov.pur.ploid$abs2_ploidy_WGS>=2.5]<-"WGD"

x.dat<-data.table(sample=colnames(x.gain.match))
pur.merge<-merge(x.dat,
                 ov.pur.ploid[,c("tumor_submitter_id","WGD")],
                 by.x=c("sample"),by.y=c("tumor_submitter_id"),
                 all.x=TRUE)

wgd.mat<-t(pur.merge[,c("WGD"),with=FALSE])
colnames(wgd.mat)<-pur.merge$sample
wgd.match<-matrix(wgd.mat[,match(colnames(x.gain.match),
                                         colnames(wgd.mat))],nrow=1)

pdf(glue("/czlab/mleventh/TCGA_phase/X_chrom_deseq/LIHC_mutation_heatmap_subtyped.pdf"),
    width=9,height=7)
custom_colors <- c("0" = "white", "1" = "red")
p1<-Heatmap(x.gain.match,
            name="Arm-level\ncopy number",
            row_title = NULL,
            row_gap = unit(1, "mm"),
            cluster_row_slices=FALSE,
            col=custom_colors,
            heatmap_legend_param = list(
              at = c("0", "1"),    # The values in the matrix
              labels = c("No change", "Gain") # New names
            ),
            show_column_dend = FALSE,
            #breaks=breaks,
            #color=cols,
            #col=col_fun,
            show_row_names = TRUE,
            show_column_names=FALSE,
            column_names_rot = 60,
            cluster_columns = TRUE,
            cluster_rows=FALSE
            #raster_by_magick=TRUE
        )

#mut_colors <- c("0" = "white", "1" = "black")
p2<-Heatmap(driver.matrix,
            name="mutation status",
            row_title = NULL,
            row_gap = unit(1, "mm"),
            cluster_row_slices=FALSE,
            #col=mut_colors,
            heatmap_legend_param = list(
              at = c("Frame_Shift_Ins","Frame_Shift_Del","Splice_Site",
                     "Nonsense_Mutation","In_Frame_Del","In_Frame_Ins",
                     "START_CODON_SNP","Missense_Mutation","RNA","3'UTR",
                     "5'UTR","5'Flank","Intron","Silent"),    # The values in the matrix
              labels = c("Frame Shift","Frame Shift","Splice Site",
                         "Nonsense Mutation","In Frame Indel","In Frame Indel",
                         "Start Codon SNP","Missense Mutation","RNA","3'UTR",
                         "5'UTR","5'Flank","Intron","Silent") # New names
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
sex_colors <- c("male" = "lightblue", "female" = "lightpink")
p3<-Heatmap(data.matrix(part.sub.mat),
            name="sex",
            row_title = NULL,
            row_gap = unit(1, "mm"),
            cluster_row_slices=FALSE,
            col=sex_colors,
            heatmap_legend_param = list(
              at = c("male", "female"),    # The values in the matrix
              labels = c("male", "female") # New names
            ),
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

hep.cols<-c("pos"="black","neg"="white")
p4<-Heatmap(data.matrix(hep.mat),
            name="hepatitis status",
            row_title = NULL,
            row_gap = unit(1, "mm"),
            cluster_row_slices=FALSE,
            col=hep.cols,
            heatmap_legend_param = list(
              at = c("pos", "neg","NA"),    # The values in the matrix
              labels = c("positive", "negative","NA") # New names
            ),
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

subtype.match<-gsub("_"," ",subtype.match)
subtype.cols<-c("Not available"="black","Focal Instability HCC"="dodgerblue2",
                "Hepatocyte-like Stem HCC"="green4","Inflammatory HCC"="#6A3D9A",
                "Wnt Pathway Activated HCC"="#FF7F00",
                "Cholangiocyte-Like Stem HCC"="gold1")
p5<-Heatmap(data.matrix(subtype.match),
            name="molecular subtype",
            row_title = NULL,
            row_gap = unit(1, "mm"),
            cluster_row_slices=FALSE,
            col=subtype.cols,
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

# p1 %v% p4 %v% p5 %v% p2 %v% p3
(p1 %v% p5 %v% p2 %v% p3)[,which(x.gain.match[1,]==1)]

dev.off()

## hypergeometric test of CTNNB1 overlap
stat.table<-data.table()
for(mut in unique(driver.mat$Hugo_Symbol)){
  background<-ncol(x.gain.match)
  trials<-colnames(x.gain.mat[,which(x.gain.mat[1,]==1),with=FALSE])
  
  ctn.row<-driver.matrix[driver.mat$Hugo_Symbol%in%c(mut),]
  ctn.pop<-names(ctn.row[(which(ctn.row%in%c("Missense_Mutation","In_Frame_Del",
                                     "Nonsense_Mutation","Splice_Site",
                                     "Frame_Shift_Del","Frame_Shift_Ins",
                                     "START_CODON_SNP",
                                     "In_Frame_Ins")))])
  # ctn.gain<-length(which(ctn.row%in%c("Missense_Mutation","In_Frame_Del",
  #                                     "Nonsense_Mutation")&
  #                          x.gain.mat[1,]==1))
  ctn.gain<-trials[trials%in%ctn.pop]
  
  hyper.p<-hypergeom_test(length(ctn.gain),length(ctn.pop),
                          background,length(trials))
  
  if(length(ctn.gain)>0){
  tmp.stat<-data.table(gene=mut,pval=hyper.p)
  stat.table<-rbind(stat.table,tmp.stat)
  }
}

stat.table$padj<-p.adjust(stat.table$pval,method="fdr")

# background<-ncol(x.gain.match)
# trials<-length(which(x.gain.mat[1,]==1))

ctn.row<-sub.merge$sample[sub.merge$SUBTYPE%in%c("Wnt_Pathway_Activated_HCC")]
ctn.pop<-length(ctn.row)
ctn.gain<-length(which(ctn.row%in%gsub("-[0-9A-Z]+$","",trials)))

hyper.p<-hypergeom_test(ctn.gain,ctn.pop,background,length(trials))
