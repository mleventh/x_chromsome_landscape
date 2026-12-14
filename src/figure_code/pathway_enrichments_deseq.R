library(data.table)
library(ggplot2)
library(fgsea)
library(DESeq2)

#CRC
dds<-readRDS(paste0(
  "/czlab/mleventh/TCGA_phase/X_chrom_deseq/nomol/november_freeze/CRC_Xa_copies_sex_aneu_flat.rds"))

res<-results(dds,name="Xa_copies")

traj.df<-fread(
  "/czlab/mleventh/TCGA_phase/X_chrom_deseq/nomol/november_freeze/shrink_LFC_results__Xa_CN_covar_absolute_aneu_sex_CRC_flat.txt")

traj.df$stat<-res$stat

#traj.df$SNR<-traj.df$log2FoldChange/traj.df$lfcSE
traj.sig<-traj.df[
  !is.na(traj.df$padj)]
traj.sig<-traj.sig[order(traj.sig$stat)]

ranks<-traj.sig$stat

ranks[is.infinite(ranks)]<-.Machine$double.xmax
names(ranks)<-traj.sig$hgnc_symbol
ranks<-ranks[!duplicated(names(ranks))]
ranks<-ranks[!is.na(names(ranks))]

#pathways<-gmtPathways("ref/Reactome_Pathways_2024.txt")
pathways<-fgsea::gmtPathways("ref/MSigDB_Hallmark_2020.txt")
names(pathways)<-gsub(" R-HSA-[0-9]+","",names(pathways))
names(pathways)<-gsub(" \\(GO:[0-9]+\\)","",names(pathways))

set.seed(42)
fgseaRes <- fgsea::fgsea(pathways, ranks,nproc=1,
                         minSize=5,maxSize=500)
print(min(fgseaRes$padj,na.rm=TRUE))

deseq.sig<-fgseaRes[fgseaRes$padj<0.1,]

pathway.plot.dt<-rbind(deseq.sig)

if(nrow(pathway.plot.dt)>0){
  pathway.plot.order<-pathway.plot.dt[order(-abs(pathway.plot.dt$NES)),]
  
  pathway.plot.order$total_pathway_size<-0
  pathway.plot.order$lead_size<-0
  
  
  for(i in 1:nrow(pathway.plot.order)){
    pathway.plot.order$total_pathway_size[i]<-length(pathways[[
      pathway.plot.order$pathway[i]]])
    pathway.plot.order$lead_size[i]<-length(strsplit(unlist(
      pathway.plot.order$leadingEdge[[i]]),","))
    
    pathway.plot.order$total_pathway_size_x[i]<-length(which(pathways[[
      pathway.plot.order$pathway[i]]]%in%gencode$gene_name[
        gencode$chr%in%c("chrX")]))
    pathway.plot.order$lead_size_x[i]<-length(which(strsplit(unlist(
      pathway.plot.order$leadingEdge[[i]]),",")%in%gencode$gene_name[
        gencode$chr%in%c("chrX")]))
  }
  
  pathway.plot.order$size_proportion<-(
    pathway.plot.order$lead_size_x/
      pathway.plot.order$total_pathway_size_x)
  
  colnames(pathway.plot.order)[
    ncol(pathway.plot.order)]<-"Proportion of enriched genes in pathway"
  
  # rename long pathway name
  # pathway.plot.order.top.combine$pathway[pathway.plot.order.top.combine$pathway%in%
  #                                          pathway.plot.order.top.combine$pathway[2]
  # ]<-"Respiratory Electron Transport, ATP Synthesis"
  
  colnames(pathway.plot.order)[
    colnames(pathway.plot.order)%in%c(
      "Proportion of enriched genes in pathway")]<-"Proportion of chrX\nDEGs"
  
  pathway.plot.order$group<-gsub("_"," ",
                                 pathway.plot.order$group)
  
  if(nrow(pathway.plot.order)>40){
    pathway.plot.order<-pathway.plot.order[order(-abs(pathway.plot.order$NES)),
    ][1:40,]
  }
}

pathway.plot.order.x<-pathway.plot.order[pathway.plot.order$lead_size_x>1]
ggplot(pathway.plot.order.x, aes(y=reorder(pathway,
                                         NES), x=NES,
)) + 
  geom_point(aes(colour=-log10(padj),size=`Proportion of chrX\nDEGs`))+
  scale_size_continuous(range = c(2, 8),
                        limits=c(0,1))+
  # scale_colour_gradient2(low = scales::muted("blue"),
  #                        mid = "white",
  #                        high = scales::muted("red"),
  # )+
  scale_colour_gradient2(high = scales::muted("blue"),
                         #mid = "white",
                         #high = scales::muted("red"),
                         #midpoint=0
  )+
  #geom_vline(xintercept=1,color="red",linetype="dashed")+
  #facet_wrap(~group,scale="free_x",ncol=1)+
  theme_classic()+
  theme(axis.text=element_text(size=6,color="black"),
        axis.title=element_text(size=6),
        legend.text=element_text(size=6),
        strip.text=element_text(size=6),
        legend.title=element_text(size=6),
        legend.key.width = unit(0.4, "cm"),
        legend.key.height = unit(0.3, "cm"))+
  xlab('Normalized enrichment score')+
  ylab('enriched pathways')+
  xlim(0,2.5)
ggsave(paste0(
  "/czlab/mleventh/TCGA_phase/X_chrom_deseq/november_freeze/CRC",
  "_Xa_gain_enriched_pathways_flat_hallmark.pdf"),
  width=3.145833,height=2.635417)
ggsave(paste0(
  "/czlab/mleventh/TCGA_phase/X_chrom_deseq/november_freeze/CRC",
  "_Xa_gain_enriched_pathways_flat_hallmark.png"),
  width=3.145833,height=2.635417)

#OV
dds<-readRDS(paste0(
  "/czlab/mleventh/TCGA_phase/X_chrom_deseq/nomol/november_freeze/OV_Xi_copies_sex_aneu_flat.rds"))

res<-results(dds,name="Xi_copies")

traj.df<-fread(
  "/czlab/mleventh/TCGA_phase/X_chrom_deseq/nomol/november_freeze/shrink_LFC_results__Xi_CN_covar_absolute_aneu_sex_OV_flat.txt")

traj.df$stat<-res$stat

#traj.df$SNR<-traj.df$log2FoldChange/traj.df$lfcSE
traj.sig<-traj.df[
  !is.na(traj.df$padj)]
traj.sig<-traj.sig[order(traj.sig$stat)]

ranks<-traj.sig$stat

ranks[is.infinite(ranks)]<-.Machine$double.xmax
names(ranks)<-traj.sig$hgnc_symbol
ranks<-ranks[!duplicated(names(ranks))]
ranks<-ranks[!is.na(names(ranks))]

#pathways<-gmtPathways("ref/Reactome_Pathways_2024.txt")
pathways<-fgsea::gmtPathways("ref/MSigDB_Hallmark_2020.txt")
names(pathways)<-gsub(" R-HSA-[0-9]+","",names(pathways))
names(pathways)<-gsub(" \\(GO:[0-9]+\\)","",names(pathways))

set.seed(42)
fgseaRes <- fgsea::fgsea(pathways, ranks,nproc=1,
                         minSize=5,maxSize=500)
print(min(fgseaRes$padj,na.rm=TRUE))

deseq.sig<-fgseaRes[fgseaRes$padj<0.1,]

pathway.plot.dt<-rbind(deseq.sig)

if(nrow(pathway.plot.dt)>0){
  pathway.plot.order<-pathway.plot.dt[order(-abs(pathway.plot.dt$NES)),]
  
  pathway.plot.order$total_pathway_size<-0
  pathway.plot.order$lead_size<-0
  
  
  for(i in 1:nrow(pathway.plot.order)){
    pathway.plot.order$total_pathway_size[i]<-length(pathways[[
      pathway.plot.order$pathway[i]]])
    pathway.plot.order$lead_size[i]<-length(strsplit(unlist(
      pathway.plot.order$leadingEdge[[i]]),","))
    
    pathway.plot.order$total_pathway_size_x[i]<-length(which(pathways[[
      pathway.plot.order$pathway[i]]]%in%gencode$gene_name[
        gencode$chr%in%c("chrX")]))
    pathway.plot.order$lead_size_x[i]<-length(which(strsplit(unlist(
      pathway.plot.order$leadingEdge[[i]]),",")%in%gencode$gene_name[
        gencode$chr%in%c("chrX")]))
  }
  
  pathway.plot.order$size_proportion<-(
    pathway.plot.order$lead_size_x/
      pathway.plot.order$total_pathway_size_x)
  
  colnames(pathway.plot.order)[
    ncol(pathway.plot.order)]<-"Proportion of enriched genes in pathway"
  
  # rename long pathway name
  # pathway.plot.order.top.combine$pathway[pathway.plot.order.top.combine$pathway%in%
  #                                          pathway.plot.order.top.combine$pathway[2]
  # ]<-"Respiratory Electron Transport, ATP Synthesis"
  
  colnames(pathway.plot.order)[
    colnames(pathway.plot.order)%in%c(
      "Proportion of enriched genes in pathway")]<-"Proportion of chrX\nDEGs"
  
  pathway.plot.order$group<-gsub("_"," ",
                                 pathway.plot.order$group)
  
  if(nrow(pathway.plot.order)>40){
    pathway.plot.order<-pathway.plot.order[order(-abs(pathway.plot.order$NES)),
    ][1:40,]
  }
}

pathway.plot.order.x<-pathway.plot.order[pathway.plot.order$lead_size_x>1]
ggplot(pathway.plot.order.x[1:10,]
       , aes(y=reorder(pathway,
                                           -NES), x=NES,
)) + 
  geom_point(aes(colour=-log10(padj),size=`Proportion of chrX\nDEGs`))+
  # scale_colour_gradient2(low = scales::muted("blue"),
  #                        mid = "white",
  #                        high = scales::muted("red"),
  # )+
  scale_colour_gradient2(high = scales::muted("blue"),
                         #mid = "white",
                         #high = scales::muted("red"),
                         #midpoint=0
  )+
  #geom_vline(xintercept=1,color="red",linetype="dashed")+
  #facet_wrap(~group,scale="free_x",ncol=1)+
  theme_classic()+
  theme(axis.text=element_text(size=6,color="black"),
        axis.title=element_text(size=6),
        legend.text=element_text(size=6),
        strip.text=element_text(size=6),
        legend.title=element_text(size=6),
        legend.key.width = unit(0.4, "cm"),
        legend.key.height = unit(0.3, "cm"))+
  xlab('Normalized enrichment score')+
  ylab('enriched pathways')+
  xlim(-3,0)
ggsave(paste0(
  "/czlab/mleventh/TCGA_phase/X_chrom_deseq/november_freeze/OV",
  "_Xi_loss_enriched_pathways_flat_hallmark_subset.pdf"),
  width=3.145833,height=2.4194)
ggsave(paste0(
  "/czlab/mleventh/TCGA_phase/X_chrom_deseq/november_freeze/OV",
  "_Xi_loss_enriched_pathways_flat_hallmark_subset.png"),
  width=3.145833,height=2.4194)

## and lastly dependencies (oops nope)