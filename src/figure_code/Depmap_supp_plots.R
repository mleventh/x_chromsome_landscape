library(data.table)
library(ggplot2)

crc.crispr<-fread(paste0("CCLE_dat/sig_dependencies/CRISPR/X_phased/gistic/",
                         "CRC_Xa_9958001_11801797_sig_cohort_retest.txt"))
crc.crispr$difference<-crc.crispr$mut_avg-crc.crispr$wt_avg

crc.crispr$label<-ifelse(crc.crispr$qval<0.1,"True","False")
## volcano for ov
ggplot(crc.crispr, aes(y=-log10(qval), x=difference,color=label
)) + 
  ggrastr::geom_point_rast(alpha=0.3,dpi=300)+
  theme_classic()+
  #geom_hline(yintercept=1,linetype="dashed",color="red")+
  # scale_color_manual(values=c("No Xa loss"="black",
  #                             "Focal Xa loss"="black"))+
  scale_color_manual("differential\ndependency",
                     values=c("True"="red",
                              "False"="black"))+
  theme(axis.text=element_text(size=6,color="black"),
        axis.title=element_text(size=6),
        legend.text=element_text(size=6,margin=margin(l=-5,b=-2,t=-2,unit="pt")),
        legend.title=element_text(size=6,margin=margin(b=-2,unit="pt")),
        legend.key = element_rect(fill = NA, color = NA),
        strip.text=element_text(size=6),
        strip.background = element_blank(),
        legend.key.spacing.y = unit(-5, "pt"),
        legend.key.spacing.x = unit(0, "pt"))+
  scale_x_continuous(breaks=seq(-1.25,1,by=0.25))+
  ggrepel::geom_text_repel(data=crc.crispr[crc.crispr$qval<0.05],aes(label=geneID),
                           size=6/.pt,max.overlaps = 10)+
  ggrepel::geom_text_repel(data=crc.crispr[crc.crispr$geneID%in%c("OGDH")],aes(label=geneID),
                           size=6/.pt)+
  #guides(fill = guide_legend(override.aes = aes(text = "")))+
  xlab('Xa:9958001-11801797 gain dependency vs\nXa:9958001-11801797 WT dependency')+
  ylab('-log10 FDR-adjusted p-value')
ggsave("CCLE_dat/plots/suppfigs/CRISPR_CRC_focal_gain.png",width=dev.size()[1],
       height=dev.size()[2])
ggsave("CCLE_dat/plots/suppfigs/CRISPR_CRC_focal_gain.pdf",width=dev.size()[1],
       height=dev.size()[2])

crc.rnai<-fread(paste0("CCLE_dat/sig_dependencies/RNAi/X_phased/gistic/",
                        "CRC_Xa_9958001_11801797_sig_cohort_retest.txt"))
crc.rnai$difference<-crc.rnai$mut_avg-crc.rnai$wt_avg

crc.rnai$label<-ifelse(crc.rnai$qval<0.1,"True","False")
## volcano for ov
ggplot(crc.rnai, aes(y=-log10(qval), x=difference,color=label
)) + 
  ggrastr::geom_point_rast(alpha=0.3,dpi=300)+
  theme_classic()+
  #geom_hline(yintercept=1,linetype="dashed",color="red")+
  # scale_color_manual(values=c("No Xa loss"="black",
  #                             "Focal Xa loss"="black"))+
  scale_color_manual("differential\ndependency",
                     values=c("True"="red",
                              "False"="black"))+
  theme(axis.text=element_text(size=6,color="black"),
        axis.title=element_text(size=6),
        legend.text=element_text(size=6,margin=margin(l=-5,b=-2,t=-2,unit="pt")),
        legend.title=element_text(size=6,margin=margin(b=-2,unit="pt")),
        legend.key = element_rect(fill = NA, color = NA),
        strip.text=element_text(size=6),
        strip.background = element_blank(),
        legend.key.spacing.y = unit(-5, "pt"),
        legend.key.spacing.x = unit(0, "pt"))+
  scale_x_continuous(breaks=seq(-1.25,1,by=0.25))+
  ggrepel::geom_text_repel(data=crc.rnai[crc.rnai$qval<0.05],aes(label=geneID),
                           size=6/.pt,max.overlaps = 10)+
  # ggrepel::geom_text_repel(data=crc.rnai[crc.rnai$geneID%in%c("OGDH")],aes(label=geneID),
  #                          size=6/.pt,max.overlaps = 20)+
  #guides(fill = guide_legend(override.aes = aes(text = "")))+
  xlab('Xa:9958001-11801797 gain dependency vs\nXa:9958001-11801797 WT dependency')+
  ylab('-log10 FDR-adjusted p-value')
ggsave("CCLE_dat/plots/suppfigs/RNAi_CRC_focal_gain.png",width=dev.size()[1],
       height=dev.size()[2])
ggsave("CCLE_dat/plots/suppfigs/RNAi_CRC_focal_gain.pdf",width=dev.size()[1],
       height=dev.size()[2])

## OGDH boxplots and other CRISPR differential dependencies
crc.crispr$group<-"CRISPR"
crc.rnai$group<-"RNAi"

dep.bool<-crc.crispr$qval<0.1&
  crc.crispr$mut_avg<(-0.5)&
  crc.crispr$difference<0
plot.dt<-rbind(crc.crispr[dep.bool],crc.rnai[
  crc.rnai$geneID%in%crc.crispr$geneID[dep.bool]])

cutoff.table.anno<-fread("CCLE_dat/X_phased/CN_cutoff_table_by_sample.txt")

cutoff.table.anno$cohort<-cutoff.table.anno$oncotree_code
cutoff.table.anno$cohort[cutoff.table.anno$oncotree_code%in%c("GB")]<-"GBM"
cutoff.table.anno$cohort[cutoff.table.anno$oncotree_code%in%c("GNOS")]<-"LGG"
cutoff.table.anno$cohort[cutoff.table.anno$oncotree_code%in%c("COAD","READ")]<-"CRC"
cutoff.table.anno$cohort[cutoff.table.anno$oncotree_code%in%c("HCC")]<-"LIHC"
cutoff.table.anno$cohort[cutoff.table.anno$oncotree_code%in%c("THAP","THFO")]<-"THCA"
cutoff.table.anno$cohort[cutoff.table.anno$oncotree_code%in%c("OS","DDCHS","FIBS","ERMS","ARMS","LMS")]<-"SARC"
cutoff.table.anno$cohort[cutoff.table.anno$oncotree_code%in%c("HCC")]<-"LIHC"
cutoff.table.anno$cohort[cutoff.table.anno$oncotree_code%in%c("HGSOC")]<-"OV"
cutoff.table.anno$cohort[cutoff.table.anno$oncotree_code%in%c("CCRCC")]<-"KIRC"
cutoff.table.anno$cohort[cutoff.table.anno$oncotree_code%in%c("IHCH")]<-"CHOL"
cutoff.table.anno$cohort[cutoff.table.anno$oncotree_code%in%c("BRCA","IDC","BRCANOS","ILC")]<-"BRCA"
cutoff.table.anno$cohort[cutoff.table.anno$oncotree_code%in%c("MEL")]<-"SKCM"
cutoff.table.anno$cohort[cutoff.table.anno$oncotree_code%in%c("TSTAD","DSTAD")]<-"STAD"

xa.gain.dt<-fread("/czlab/mleventh/CCLE_phase/AS_CN_analyze/review/recover/CCLE_TCGA_gistic_changes.txt")
xa.gain.dt$locus<-paste0(xa.gain.dt$chr,":",xa.gain.dt$start,"-",xa.gain.dt$end)

achill<-fread("CCLE_dat/6_9_crisprdat/CRISPRGeneEffect.csv",sep=",",header=T,stringsAsFactors=F)

colnames(achill)[1]<-"ModelID"
colnames(achill)<-gsub(" \\([0-9]+\\)","",colnames(achill))

metadata<-cutoff.table.anno
sub.chrt<-"CRC"

meta.sub<-metadata[metadata$cohort%in%c("CRC")]

meta.sub.mut<-metadata[metadata$cohort%in%c("CRC")&
                         metadata$sample_id%in%xa.gain.dt$sample_id[
                           xa.gain.dt$xa_gain&xa.gain.dt$locus%in%c("Xa:9958001-11801797")
                         ]]

sig.genes<-intersect(crc.crispr$geneID,
                     crc.rnai$geneID[
                       crc.rnai$geneID%in%crc.crispr$geneID[dep.bool]])

plot.dep<-data.table()
for(subgene in sig.genes){
  achill.plot<-data.table(Gene=subgene,
                          value=unlist(achill[
                            achill$ModelID%in%meta.sub$participant,
                            colnames(achill)%in%
                              c(subgene),with=FALSE]),
                          tissue=sub.chrt,
                          locus="Xa:9958001-11801797",
                          chromothripsis="No Xa gain",
                          ModelID=unlist(achill$ModelID[
                            achill$ModelID%in%meta.sub$participant])
  )
  achill.plot$chromothripsis[achill.plot$ModelID%in%
                               meta.sub.mut$participant]<-"Focal Xa gain"
  plot.dep<-rbind(plot.dep,achill.plot)
}

plot.dep$chromothripsis[plot.dep$chromothripsis%in%c("Focal Xa gain")]<-"Focal Xa gain CRISPR"

## bring in RNAi
achill<-fread("CCLE_dat/RNAi/D2_combined_gene_dep_scores.csv",sep=",",header=T,stringsAsFactors=F)

achill.t<-as.data.table(t(achill[,2:ncol(achill)]))

colnames(achill.t)<-gsub(" \\([0-9]+\\)","",achill$V1)
achill.t$ModelID<-gsub("_.*","",colnames(achill)[2:ncol(achill)])

achill<-as.data.table(achill.t)

meta.sub.mut<-metadata[metadata$cohort%in%c(sub.chrt)&
                         metadata$sample_id%in%xa.gain.dt$sample_id[
                           xa.gain.dt$xa_gain&xa.gain.dt$locus%in%c("Xa:9958001-11801797")
                         ]]

for(subgene in sig.genes){
  achill.plot<-data.table(Gene=subgene,
                          value=unlist(achill[
                            achill$ModelID%in%meta.sub.mut$sample_id,
                            colnames(achill)%in%
                              c(subgene),with=FALSE]),
                          tissue=sub.chrt,
                          locus="Xa:9958001-11801797",
                          chromothripsis="Focal Xa gain RNAi",
                          ModelID=unlist(achill$ModelID[
                            achill$ModelID%in%meta.sub.mut$sample_id])
  )
  
  plot.dep<-rbind(plot.dep,achill.plot)
}

plot.dep$Gene_factor<-factor(plot.dep$Gene,levels=c("OGDH","RHOA","COX20","GCSH",
                                                    "SNRNP35","YBX1","KCNA10","TRPM7",
                                                    "BRMS1","CAPZB","MLX"))
plot.dep$status<-factor(plot.dep$chromothripsis,levels=c("No Xa gain",
                                                         "Focal Xa gain CRISPR",
                                                         "Focal Xa gain RNAi"))

ggplot(plot.dep[plot.dep$Gene%in%c("OGDH")], aes(y=value, x=Gene_factor,fill=status
)) + 
  geom_boxplot(outliers=FALSE,outlier.shape=NA,
               position=position_dodge(width=0.8))+
  geom_point(position=position_dodge(width=0.8),
             aes(group=status),shape=1,
             size=1)+
  geom_hline(yintercept=-0.5,linetype="dashed",color="black")+
  theme_classic()+
  # scale_color_manual(values=c("No Xa loss"="black",
  #                             "Focal Xa loss"="black"))+
  scale_fill_manual("Xa copy number",values=c("No Xa gain"="#1f77b4",
                                                        "Focal Xa gain CRISPR"="#ff7f0e",
                                                        "Focal Xa gain RNAi"="#9467bd"))+
  theme(axis.text=element_text(size=6,color="black"),
        axis.title=element_text(size=6),
        legend.text=element_text(size=6),
        legend.title=element_text(size=6),
        strip.text=element_text(size=6),
        strip.background = element_blank())+
  # geom_text_repel(data=test.df[test.df$qval_tau<0.1],aes(label=`Fly Symbol`),
  #                 size=5,max.overlaps = 10)+
  #guides(fill = guide_legend(override.aes = aes(text = "")))+
  xlab('Gene')+
  ylab('Dependency score')
ggsave("CCLE_dat/plots/suppfigs/gistic_OGDH.png",width=2.906250,
       height=1.302083)
ggsave("CCLE_dat/plots/suppfigs/gistic_OGDH.pdf",width=2.906250,
       height=1.302083)

## scatter plot where sigs are highlighted, axes are fold changes/differences
plot.dt<-merge(crc.crispr,crc.rnai,by=c("geneID"),suffixes=c("_crispr","_RNAi"))

plot.dt$label<-"No differential\ndependency"
plot.dt$label[plot.dt$qval_crispr<0.1]<-"CRISPR differential\ndependency"
plot.dt$label[plot.dt$qval_RNAi<0.1]<-"RNAi differential\ndependency"
plot.dt$label[plot.dt$qval_crispr<0.1&plot.dt$qval_RNAi<0.1]<-"CRISPR and RNAi\ndifferential dependency"

ggplot(plot.dt, aes(y=difference_RNAi, x=difference_crispr,color=label
)) + 
  geom_point(alpha=0.5)+
  theme_classic()+
  # scale_color_manual(values=c("No Xa loss"="black",
  #                             "Focal Xa loss"="black"))+
  scale_color_manual("differential dependency",values=c("No differential\ndependency"="black",
                             "CRISPR differential\ndependency"="#1f77b4",
                             "RNAi differential\ndependency"="#ff7f0e",
                             "CRISPR and RNAi\ndifferential dependency"="#9467bd"))+
  theme(axis.text=element_text(size=6,color="black"),
        axis.title=element_text(size=6),
        legend.text=element_text(size=6),
        legend.title=element_text(size=6),
        strip.text=element_text(size=6),
        strip.background = element_blank())+
  # geom_text_repel(data=test.df[test.df$qval_tau<0.1],aes(label=`Fly Symbol`),
  #                 size=5,max.overlaps = 10)+
  #guides(fill = guide_legend(override.aes = aes(text = "")))+
  xlab('Difference Xi loss vs Xi WT CRISPR')+
  ylab('Difference Xi loss vs Xi WT RNAi')
ggsave("CCLE_dat/plots/suppfigs/gistic_sig_genes.png",width=dev.size()[1],
       height=dev.size()[2])
ggsave("CCLE_dat/plots/suppfigs/gistic_sig_genes.pdf",width=dev.size()[1],
       height=dev.size()[2])

crc.crispr<-fread(paste0("CCLE_dat/sig_dependencies/CRISPR/X_phased/",
                         "STAD_Xa_gain_sig_cohort_retest.txt"))
crc.crispr$difference<-crc.crispr$mut_avg-crc.crispr$wt_avg

crc.rnai<-fread(paste0("CCLE_dat/sig_dependencies/RNAi/X_phased/",
                       "STAD_Xa_gain_sig_cohort_retest.txt"))
crc.rnai$difference<-crc.rnai$mut_avg-crc.rnai$wt_avg

## scatter plot where sigs are highlighted, axes are fold changes/differences
plot.dt<-merge(crc.crispr,crc.rnai,by=c("geneID"),suffixes=c("_crispr","_RNAi"))

crc.crispr<-fread(paste0("CCLE_dat/sig_dependencies/CRISPR/X_phased/",
                         "OV_Xi_del_sig_cohort_retest.txt"))
crc.crispr$difference<-crc.crispr$mut_avg-crc.crispr$wt_avg

crc.rnai<-fread(paste0("CCLE_dat/sig_dependencies/RNAi/X_phased/",
                       "OV_Xi_del_sig_cohort_retest.txt"))
crc.rnai$difference<-crc.rnai$mut_avg-crc.rnai$wt_avg

## scatter plot where sigs are highlighted, axes are fold changes/differences
plot.dt<-merge(crc.crispr,crc.rnai,by=c("geneID"),suffixes=c("_crispr","_RNAi"))

ov.crispr<-fread(paste0("CCLE_dat/sig_dependencies/CRISPR/X_phased/OV",
                        "_Xi_del_sig_cohort_retest.txt"))

ov.crispr$difference<-ov.crispr$mut_avg-ov.crispr$wt_avg

ov.crispr$label<-ifelse(ov.crispr$qval<0.1,"True","False")
## volcano for ov
ggplot(ov.crispr, aes(y=-log10(qval), x=difference,color=label
                      )) + 
  ggrastr::geom_point_rast(alpha=0.3,dpi=300)+
  theme_classic()+
  #geom_hline(yintercept=1,linetype="dashed",color="red")+
  # scale_color_manual(values=c("No Xa loss"="black",
  #                             "Focal Xa loss"="black"))+
  scale_color_manual("differential\ndependency",
                    values=c("True"="red",
                             "False"="black"))+
  theme(axis.text=element_text(size=6,color="black"),
        axis.title=element_text(size=6),
        legend.text=element_text(size=6,margin=margin(l=-5,b=-2,t=-2,unit="pt")),
        legend.title=element_text(size=6,margin=margin(b=-2,unit="pt")),
        legend.key = element_rect(fill = NA, color = NA),
        strip.text=element_text(size=6),
        strip.background = element_blank(),
        legend.key.spacing.y = unit(-5, "pt"),
        legend.key.spacing.x = unit(0, "pt"))+
  scale_x_continuous(breaks=c(-0.5,-0.25,0,0.25,0.5))+
  ggrepel::geom_text_repel(data=ov.crispr[ov.crispr$qval<0.1],aes(label=geneID),
                  size=6/.pt,max.overlaps = 10)+
  #guides(fill = guide_legend(override.aes = aes(text = "")))+
  xlab('Difference Xi loss vs Xi WT')+
  ylab('-log10 FDR-adjusted p-value')
ggsave("CCLE_dat/plots/suppfigs/OV_del_crispr.png",width=dev.size()[1],
       height=dev.size()[2])
ggsave("CCLE_dat/plots/suppfigs/OV_del_crispr.pdf",width=dev.size()[1],
       height=dev.size()[2])

ov.crispr.rna<-fread(paste0("CCLE_dat/sig_dependencies/RNAi/X_phased/OV",
                        "_Xi_del_sig_cohort_retest.txt"))

ov.crispr$difference<-ov.crispr$mut_avg-ov.crispr$wt_avg

ov.crispr$label<-ifelse(ov.crispr$qval<0.1,"True","False")
## volcano for ov
ggplot(ov.crispr, aes(y=-log10(qval), x=difference,color=label
)) + 
  ggrastr::geom_point_rast(alpha=0.3,dpi=300)+
  theme_classic()+
  #geom_hline(yintercept=1,linetype="dashed",color="red")+
  # scale_color_manual(values=c("No Xa loss"="black",
  #                             "Focal Xa loss"="black"))+
  scale_color_manual("differential\ndependency",
                     values=c("True"="red",
                              "False"="black"))+
  theme(axis.text=element_text(size=6,color="black"),
        axis.title=element_text(size=6),
        legend.text=element_text(size=6,margin=margin(l=-5,b=-2,t=-2,unit="pt")),
        legend.title=element_text(size=6,margin=margin(b=-2,unit="pt")),
        legend.key = element_rect(fill = NA, color = NA),
        strip.text=element_text(size=6),
        strip.background = element_blank(),
        legend.key.spacing.y = unit(-5, "pt"),
        legend.key.spacing.x = unit(0, "pt"))+
  scale_x_continuous(breaks=c(-0.5,-0.25,0,0.25,0.5))+
  ggrepel::geom_text_repel(data=ov.crispr[ov.crispr$qval<0.1],aes(label=geneID),
                           size=6/.pt,max.overlaps = 10)+
  #guides(fill = guide_legend(override.aes = aes(text = "")))+
  xlab('Difference Xi loss vs Xi WT')+
  ylab('-log10 FDR-adjusted p-value')
ggsave("CCLE_dat/plots/suppfigs/OV_del_rnai.png",width=2.53,
       height=dev.size()[2])
ggsave("CCLE_dat/plots/suppfigs/OV_del_rnai.pdf",width=2.53,
       height=dev.size()[2])