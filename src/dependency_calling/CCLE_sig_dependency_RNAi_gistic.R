library(data.table)
library(ggplot2)
library(ComplexHeatmap)
library(circlize)
library(glue)
library(optparse)

GeomSplitViolin <- ggproto("GeomSplitViolin", GeomViolin, 
                           draw_group = function(self, data, ..., draw_quantiles = NULL) {
                             data <- transform(data, xminv = x - violinwidth * (x - xmin), xmaxv = x + violinwidth * (xmax - x))
                             grp <- data[1, "group"]
                             newdata <- plyr::arrange(transform(data, x = if (grp %% 2 == 1) xminv else xmaxv), if (grp %% 2 == 1) y else -y)
                             newdata <- rbind(newdata[1, ], newdata, newdata[nrow(newdata), ], newdata[1, ])
                             newdata[c(1, nrow(newdata) - 1, nrow(newdata)), "x"] <- round(newdata[1, "x"])
                             
                             if (length(draw_quantiles) > 0 & !scales::zero_range(range(data$y))) {
                               stopifnot(all(draw_quantiles >= 0), all(draw_quantiles <=
                                                                         1))
                               quantiles <- ggplot2:::create_quantile_segment_frame(data, draw_quantiles)
                               aesthetics <- data[rep(1, nrow(quantiles)), setdiff(names(data), c("x", "y")), drop = FALSE]
                               aesthetics$alpha <- rep(1, nrow(quantiles))
                               both <- cbind(quantiles, aesthetics)
                               quantile_grob <- GeomPath$draw_panel(both, ...)
                               ggplot2:::ggname("geom_split_violin", grid::grobTree(GeomPolygon$draw_panel(newdata, ...), quantile_grob))
                             }
                             else {
                               ggplot2:::ggname("geom_split_violin", GeomPolygon$draw_panel(newdata, ...))
                             }
                           })

geom_split_violin <- function(mapping = NULL, data = NULL, stat = "ydensity", position = "identity", ..., 
                              draw_quantiles = NULL, trim = TRUE, scale = "area", na.rm = FALSE, 
                              show.legend = NA, inherit.aes = TRUE) {
  layer(data = data, mapping = mapping, stat = stat, geom = GeomSplitViolin, 
        position = position, show.legend = show.legend, inherit.aes = inherit.aes, 
        params = list(trim = trim, scale = scale, draw_quantiles = draw_quantiles, na.rm = na.rm, ...))
}

sig.res<-fread("/czlab/mleventh/CCLE_phase/AS_CN_analyze/review/recover/CCLE_TCGA_gistic_changes.txt")

sig.res$locus<-paste0(sig.res$chr,":",sig.res$start,"-",sig.res$end)

sig.res[,"Xa_gain_count":=sum(xa_gain),by=c("locus","cohort")]
sig.res[,"Xi_gain_count":=sum(xi_gain),by=c("locus","cohort")]
sig.res[,"Xa_loss_count":=sum(xa_loss),by=c("locus","cohort")]
sig.res[,"Xi_loss_count":=sum(xi_loss),by=c("locus","cohort")]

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
cutoff.table.anno$cohort[cutoff.table.anno$oncotree_code%in%c("DSTAD","TSTAD")]<-"STAD"

achill<-fread("CCLE_dat/RNAi/D2_combined_gene_dep_scores.csv",sep=",",header=T,stringsAsFactors=F)

achill.t<-as.data.table(t(achill[,2:ncol(achill)]))

colnames(achill.t)<-gsub(" \\([0-9]+\\)","",achill$V1)
achill.t$ModelID<-gsub("_.*","",colnames(achill)[2:ncol(achill)])

achill<-as.data.table(achill.t)

metadata<-cutoff.table.anno

xa.gain.dt<-sig.res[sig.res$Xa_gain_count>=3,]
xi.gain.dt<-sig.res[sig.res$Xi_gain_count>=3,]
xa.loss.dt<-sig.res[sig.res$Xa_loss_count>=3,]
xi.loss.dt<-sig.res[sig.res$Xi_loss_count>=3,]

## first focal Xa gain
for(loc in unique(xa.gain.dt$locus)){
  locus.label<-gsub(":|-","_",loc)
  print(loc)
  for(tissue in unique(xa.gain.dt$cohort[xa.gain.dt$locus%in%c(loc)])){
    print(tissue)
    stat.df<-data.table()
    meta.sub<-metadata[metadata$cohort%in%c(tissue)]
    
    meta.sub.mut<-metadata[metadata$cohort%in%c(tissue)&
                             metadata$sample_id%in%
                             xa.gain.dt$sample_id[
                               xa.gain.dt$locus%in%c(loc)&
                                 xa.gain.dt$xa_gain
                             ]]
    
    achill.mut<-achill[achill$ModelID%in%meta.sub.mut$sample_id,]
    achill.wt<- achill[achill$ModelID%in%meta.sub$sample_id&
                         !achill$ModelID%in%meta.sub.mut$sample_id,]
    if(nrow(achill.mut)>=3&nrow(achill.wt)>=3){
      for(gene in colnames(achill)[2:ncol(achill)]){
        
        sub.mut<-achill.mut[!is.na(achill.mut[[gene]]),]
        sub.wt<-achill.wt[!is.na(achill.wt[[gene]]),]
        
        if(nrow(sub.mut)>=3&nrow(sub.wt)>=3){
          p.value<-tryCatch(t.test(as.numeric(unlist(achill.mut[,gene,with=FALSE])),
                                   as.numeric(unlist(achill.wt[,gene,with=FALSE])),
                                   var.equal = FALSE,na.action=na.omit)$p.value,
                            error=function(e){1})
          
          n.essential<-length(which(achill.mut[,gene,with=FALSE]<(-0.5)))
          
          temp.stat<-data.table(lineage=tissue,geneID=gene,
                                p_val=p.value,fold_change=NA,
                                mut_avg=mean(as.numeric(achill.mut[[gene]]),na.rm=TRUE),
                                wt_avg=mean(as.numeric(achill.wt[[gene]]),na.rm=TRUE),
                                percent_essential=n.essential/nrow(achill.mut)
          )
          
          stat.df<-rbind(stat.df,temp.stat)
        }
        
      }
      stat.df$qval<-p.adjust(stat.df$p_val,method="fdr")
      print(stat.df[stat.df$qval<0.1])
      
      tissue.name<-gsub("\\/|\\s","_",tissue)
      write.table(stat.df,paste0("CCLE_dat/sig_dependencies/RNAi/X_phased/gistic/",tissue.name,
                                 "_",locus.label,"_sig_cohort_retest.txt"),sep='\t',quote=F,row.names=F)
    }
  }
}

## perform pathway enrichemnts for significant dependencies in Bowel,Lung,Lymphoid,Esoph/Stomach (gprofiler)
library(gprofiler2)

sig.files<-dir("CCLE_dat/sig_dependencies/RNAi/X_phased/gistic/",pattern="Xa_[0-9]+_[0-9]+_sig_cohort_retest.txt")

# for(ct in sig.files){
#   
#   sig.dep<-fread(paste0("CCLE_dat/sig_dependencies/RNAi/X_phased/gistic/",ct))
#   
#   if(length(which(sig.dep$qval<0.1&
#                   sig.dep$percent_essential>0))){
#     gostres <- gost(query = sig.dep$geneID[sig.dep$qval<0.1&
#                                              sig.dep$percent_essential>0.5],
#                     organism = "hsapiens", ordered_query = FALSE,
#                     multi_query = FALSE, significant = TRUE, exclude_iea = FALSE,
#                     measure_underrepresentation = FALSE, evcodes = TRUE,
#                     user_threshold = 0.05,correction="g_SCS",
#                     domain_scope = "annotated",
#                     numeric_ns = "", as_short_link = FALSE)
#     
#     res<-gostres$result
#     
#     if(!is.null(res)){
#       enrich.sig<-res[res$term_size<500&res$intersection_size>2,]
#       
#       if(nrow(enrich.sig)>0){
#         print(ct)
#         enrich.sig$overlaps<-unlist(enrich.sig$intersection)
#         
#         write.table(enrich.sig[,c("term_name","source","p_value","term_size",
#                                   "intersection_size","overlaps")],
#                     paste0("CCLE_dat/sig_dependencies/RNAi/X_phased/pathway_enrichments/",
#                            gsub("\\.txt","",ct),"_pathways.txt"),
#                     sep='\t',quote=F,row.names=F)
#       }
#     }
#   }
# }

## plot violin plots of significant dependencies for chromothripsis cells
sub.dep<-data.table()
plot.dep<-data.table()

for(ct in sig.files){
  sig.dep<-fread(paste0("CCLE_dat/sig_dependencies/RNAi/X_phased/gistic/",
                        ct))
  
  sig.ess<-sig.dep[sig.dep$qval<0.1&
                     sig.dep$percent_essential>0.5,]
  
  sub.dep<-rbind(sub.dep,sig.ess)
  
  sub.chrt<-gsub("_Xa.*","",ct)
  sub.loc<-stringr::str_extract(ct,"Xa_[0-9]+_[0-9]+")
  sub.loc<-gsub("(Xa)_([0-9]+)","\\1:\\2",sub.loc)
  sub.loc<-gsub("([0-9]+)_([0-9]+)","\\1-\\2",sub.loc)
  
  meta.sub<-metadata[metadata$cohort%in%c(sub.chrt)]
  
  meta.sub.mut<-metadata[metadata$cohort%in%c(sub.chrt)&
                           metadata$sample_id%in%xa.gain.dt$sample_id[
                             xa.gain.dt$xa_gain&xa.gain.dt$locus%in%c(sub.loc)
                           ]]
  
  for(subgene in sig.ess$geneID){
    achill.plot<-data.table(Gene=subgene,
                            value=unlist(achill[
                              achill$ModelID%in%meta.sub$sample_id,
                              colnames(achill)%in%
                                c(subgene),with=FALSE]),
                            tissue=sub.chrt,
                            locus=sub.loc,
                            chromothripsis="No Xa gain",
                            ModelID=unlist(achill$ModelID[
                              achill$ModelID%in%meta.sub$sample_id])
    )
    achill.plot$chromothripsis[achill.plot$ModelID%in%
                                 meta.sub.mut$sample_id]<-"Focal Xa gain"
    plot.dep<-rbind(plot.dep,achill.plot)
  }
}

## enriched pathways across tissues
# gostres <- gost(query = sub.dep$geneID,
#                 organism = "hsapiens", ordered_query = FALSE,
#                 multi_query = FALSE, significant = TRUE, exclude_iea = FALSE,
#                 measure_underrepresentation = FALSE, evcodes = TRUE,
#                 user_threshold = 0.05,correction="g_SCS",
#                 domain_scope = "annotated",
#                 numeric_ns = "", as_short_link = FALSE)
# 
# res<-gostres$result
# 
# if(!is.null(res)){
#   enrich.sig<-res[res$term_size<500&res$intersection_size>2,]
# }

colnames(plot.dep)[colnames(plot.dep)%in%c("chromothripsis")]<-"Xa status"

## violin plots of significant dependencies by tissue
ggplot(plot.dep, aes(y=value, x=Gene,fill=`Xa status`)) + 
  geom_split_violin()+
  geom_point(data=plot.dep[plot.dep$`Xa status`%in%
                             c("Xa gain")],
             size=1,alpha=0.8)+
  theme_classic()+
  facet_wrap(~tissue+locus,scale="free_y")+
  scale_color_manual(values=c("No Xa gain"="black",
                              "Focal Xa gain"="black"))+
  scale_fill_manual(values=c("No Xa gain"="#1f77b4",
                             "Focal Xa gain"="#ff7f0e"))+
  theme(axis.text=element_text(size=6,color="black"),
        axis.title=element_text(size=6),
        legend.text=element_text(size=6),
        legend.title=element_text(size=6),
        strip.text=element_text(size=6),
        strip.background = element_blank())+
  # geom_text_repel(data=test.df[test.df$qval_tau<0.1],aes(label=`Fly Symbol`),
  #                 size=5,max.overlaps = 10)+
  #guides(fill = guide_legend(override.aes = aes(text = "")))+
  geom_hline(aes(yintercept=(-0.5)), colour="blue", linetype="dashed")+
  ylab('Standardized dependency')+
  xlab('Gene')+
  coord_flip()
ggsave("CCLE_dat/plots/RNAi_sig_dep_by_cohort_gistic_Xa_gain_retest.pdf",width=5.01,height=2.785)
ggsave("CCLE_dat/plots/RNAi_sig_dep_by_cohort_gistic_Xa_gain_retest.png",width=5.01,height=2.785)

## Xi loss loci
# for(loc in unique(xi.loss.dt$locus)){
#   locus.label<-gsub(":|-","_",loc)
#   print(loc)
#   for(tissue in unique(xi.loss.dt$cohort[xi.loss.dt$locus%in%c(loc)])){
#     print(tissue)
#     stat.df<-data.table()
#     meta.sub<-metadata[metadata$cohort%in%c(tissue)]
#     
#     meta.sub.mut<-metadata[metadata$cohort%in%c(tissue)&
#                              metadata$sample_id%in%
#                              xi.loss.dt$sample_id[
#                                xi.loss.dt$locus%in%c(loc)&
#                                  xi.loss.dt$xi_loss
#                              ]]
#     
#     achill.mut<-achill[achill$ModelID%in%meta.sub.mut$sample_id,]
#     achill.wt<- achill[achill$ModelID%in%meta.sub$sample_id&
#                          !achill$ModelID%in%meta.sub.mut$sample_id,]
#     if(nrow(achill.mut)>=3&nrow(achill.wt)>=3){
#       for(gene in colnames(achill)[2:ncol(achill)]){
#         p.value<-tryCatch(t.test(as.numeric(unlist(achill.mut[,gene,with=FALSE])),
#                                  as.numeric(unlist(achill.wt[,gene,with=FALSE])),
#                                  alternative="less",na.action=na.omit)$p.value,
#                           error=function(e){1})
#         
#         n.essential<-length(which(achill.mut[,gene,with=FALSE]<(-0.5)))
#         
#         temp.stat<-data.table(lineage=tissue,geneID=gene,
#                               p_val=p.value,fold_change=NA,
#                               mut_avg=mean(as.numeric(achill.mut[[gene]]),na.rm=TRUE),
#                               wt_avg=mean(as.numeric(achill.wt[[gene]]),na.rm=TRUE),
#                               percent_essential=n.essential/nrow(achill.mut)
#         )
#         
#         stat.df<-rbind(stat.df,temp.stat)
#         
#       }
#       stat.df$qval<-p.adjust(stat.df$p_val,method="fdr")
#       print(stat.df[stat.df$qval<0.1])
#       
#       tissue.name<-gsub("\\/|\\s","_",tissue)
#       write.table(stat.df,paste0("CCLE_dat/sig_dependencies/RNAi/X_phased/gistic/",tissue.name,
#                                  "_",locus.label,"_sig_cohort_xi_loss.txt"),sep='\t',quote=F,row.names=F)
#     }
#   }
# }
# 
# ## perform pathway enrichemnts for significant dependencies in Bowel,Lung,Lymphoid,Esoph/Stomach (gprofiler)
# sig.files<-dir("CCLE_dat/sig_dependencies/RNAi/X_phased/gistic/",pattern="xi_loss")
# 
# 
# ## plot violin plots of significant dependencies for chromothripsis cells
# sub.dep<-data.table()
# plot.dep<-data.table()
# 
# for(ct in sig.files){
#   sig.dep<-fread(paste0("CCLE_dat/sig_dependencies/RNAi/X_phased/gistic/",
#                         ct))
#   
#   sig.ess<-sig.dep[sig.dep$qval<0.1&
#                      sig.dep$percent_essential>0.5,]
#   
#   sub.dep<-rbind(sub.dep,sig.ess)
#   
#   sub.chrt<-gsub("_Xi.*","",ct)
#   sub.loc<-stringr::str_extract(ct,"Xi_[0-9]+_[0-9]+")
#   sub.loc<-gsub("(Xi)_([0-9]+)","\\1:\\2",sub.loc)
#   sub.loc<-gsub("([0-9]+)_([0-9]+)","\\1-\\2",sub.loc)
#   
#   meta.sub<-metadata[metadata$cohort%in%c(sub.chrt)]
#   
#   meta.sub.mut<-metadata[metadata$cohort%in%c(sub.chrt)&
#                            metadata$sample_id%in%xi.loss.dt$sample_id[
#                              xi.loss.dt$xi_loss&xi.loss.dt$locus%in%c(sub.loc)
#                            ]]
#   
#   for(subgene in sig.ess$geneID){
#     achill.plot<-data.table(Gene=subgene,
#                             value=unlist(achill[
#                               achill$ModelID%in%meta.sub$sample_id,
#                               colnames(achill)%in%
#                                 c(subgene),with=FALSE]),
#                             tissue=sub.chrt,
#                             locus=sub.loc,
#                             chromothripsis="No Xi loss",
#                             ModelID=unlist(achill$ModelID[
#                               achill$ModelID%in%meta.sub$sample_id])
#     )
#     achill.plot$chromothripsis[achill.plot$ModelID%in%
#                                  meta.sub.mut$sample_id]<-"Focal Xi loss"
#     plot.dep<-rbind(plot.dep,achill.plot)
#   }
# }
# 
# ## enriched pathways across tissues
# gostres <- gost(query = sub.dep$geneID,
#                 organism = "hsapiens", ordered_query = FALSE,
#                 multi_query = FALSE, significant = TRUE, exclude_iea = FALSE,
#                 measure_underrepresentation = FALSE, evcodes = TRUE,
#                 user_threshold = 0.05,correction="g_SCS",
#                 domain_scope = "annotated",
#                 numeric_ns = "", as_short_link = FALSE)
# 
# res<-gostres$result
# 
# if(!is.null(res)){
#   enrich.sig<-res[res$term_size<500&res$intersection_size>2,]
# }
# 
# colnames(plot.dep)[colnames(plot.dep)%in%c("chromothripsis")]<-"Xi status"
# 
# ## violin plots of significant dependencies by tissue
# ggplot(plot.dep, aes(y=value, x=Gene,fill=`Xi status`)) + 
#   geom_split_violin()+
#   geom_point(data=plot.dep[plot.dep$`Xi status`%in%
#                              c("Focal Xi loss")],
#              size=1,alpha=0.8)+
#   theme_classic()+
#   facet_wrap(~tissue+locus,scale="free_y")+
#   scale_color_manual(values=c("No Xi loss"="black",
#                               "Focal Xi loss"="black"))+
#   scale_fill_manual(values=c("No Xi loss"="#1f77b4",
#                              "Focal Xi loss"="#ff7f0e"))+
#   theme(axis.text=element_text(size=6,color="black"),
#         axis.title=element_text(size=6),
#         legend.text=element_text(size=6),
#         legend.title=element_text(size=6),
#         strip.text=element_text(size=6),
#         strip.background = element_blank())+
#   # geom_text_repel(data=test.df[test.df$qval_tau<0.1],aes(label=`Fly Symbol`),
#   #                 size=5,max.overlaps = 10)+
#   #guides(fill = guide_legend(override.aes = aes(text = "")))+
#   geom_hline(aes(yintercept=(-0.5)), colour="blue", linetype="dashed")+
#   ylab('Standardized dependency')+
#   xlab('Gene')+
#   coord_flip()
# ggsave("CCLE_dat/plots/RNAi_sig_dep_by_cohort_gistic_Xi_loss.pdf",width=3.666667,height=2.947917)
# ggsave("CCLE_dat/plots/RNAi_sig_dep_by_cohort_gistic_Xi_loss.png",width=3.666667,height=2.947917)
# 
# ## Xa loss loci
# for(loc in unique(xa.loss.dt$locus)){
#   locus.label<-gsub(":|-","_",loc)
#   print(loc)
#   for(tissue in unique(xa.loss.dt$cohort[xa.loss.dt$locus%in%c(loc)])){
#     print(tissue)
#     stat.df<-data.table()
#     meta.sub<-metadata[metadata$cohort%in%c(tissue)]
#     
#     meta.sub.mut<-metadata[metadata$cohort%in%c(tissue)&
#                              metadata$sample_id%in%
#                              xa.loss.dt$sample_id[
#                                xa.loss.dt$locus%in%c(loc)&
#                                  xa.loss.dt$xa_loss
#                              ]]
#     
#     achill.mut<-achill[achill$ModelID%in%meta.sub.mut$sample_id,]
#     achill.wt<- achill[achill$ModelID%in%meta.sub$sample_id&
#                          !achill$ModelID%in%meta.sub.mut$sample_id,]
#     if(nrow(achill.mut)>=3&nrow(achill.wt)>=3){
#       for(gene in colnames(achill)[2:ncol(achill)]){
#         p.value<-tryCatch(t.test(as.numeric(unlist(achill.mut[,gene,with=FALSE])),
#                                  as.numeric(unlist(achill.wt[,gene,with=FALSE])),
#                                  alternative="less",na.action=na.omit)$p.value,
#                           error=function(e){1})
#         
#         n.essential<-length(which(achill.mut[,gene,with=FALSE]<(-0.5)))
#         
#         temp.stat<-data.table(lineage=tissue,geneID=gene,
#                               p_val=p.value,fold_change=NA,
#                               mut_avg=mean(as.numeric(achill.mut[[gene]]),na.rm=TRUE),
#                               wt_avg=mean(as.numeric(achill.wt[[gene]]),na.rm=TRUE),
#                               percent_essential=n.essential/nrow(achill.mut)
#         )
#         
#         stat.df<-rbind(stat.df,temp.stat)
#         
#       }
#       stat.df$qval<-p.adjust(stat.df$p_val,method="fdr")
#       print(stat.df[stat.df$qval<0.1])
#       
#       tissue.name<-gsub("\\/|\\s","_",tissue)
#       write.table(stat.df,paste0("CCLE_dat/sig_dependencies/RNAi/X_phased/gistic/",tissue.name,
#                                  "_",locus.label,"_sig_cohort_xa_loss.txt"),sep='\t',quote=F,row.names=F)
#     }
#   }
# }
# 
# ## perform pathway enrichemnts for significant dependencies in Bowel,Lung,Lymphoid,Esoph/Stomach (gprofiler)
# sig.files<-dir("CCLE_dat/sig_dependencies/RNAi/X_phased/gistic/",pattern="xa_loss")
# 
# ## plot violin plots of significant dependencies for chromothripsis cells
# sub.dep<-data.table()
# plot.dep<-data.table()
# 
# for(ct in sig.files){
#   sig.dep<-fread(paste0("CCLE_dat/sig_dependencies/RNAi/X_phased/gistic/",
#                         ct))
#   
#   sig.ess<-sig.dep[sig.dep$qval<0.1&
#                      sig.dep$percent_essential>0.5,]
#   
#   sub.dep<-rbind(sub.dep,sig.ess)
#   
#   sub.chrt<-gsub("_Xa.*","",ct)
#   sub.loc<-stringr::str_extract(ct,"Xa_[0-9]+_[0-9]+")
#   sub.loc<-gsub("(Xa)_([0-9]+)","\\1:\\2",sub.loc)
#   sub.loc<-gsub("([0-9]+)_([0-9]+)","\\1-\\2",sub.loc)
#   
#   meta.sub<-metadata[metadata$cohort%in%c(sub.chrt)]
#   
#   meta.sub.mut<-metadata[metadata$cohort%in%c(sub.chrt)&
#                            metadata$sample_id%in%xa.loss.dt$sample_id[
#                              xa.loss.dt$xa_loss&xa.loss.dt$locus%in%c(sub.loc)
#                            ]]
#   
#   for(subgene in sig.ess$geneID){
#     achill.plot<-data.table(Gene=subgene,
#                             value=unlist(achill[
#                               achill$ModelID%in%meta.sub$sample_id,
#                               colnames(achill)%in%
#                                 c(subgene),with=FALSE]),
#                             tissue=sub.chrt,
#                             locus=sub.loc,
#                             chromothripsis="No Xa loss",
#                             ModelID=unlist(achill$ModelID[
#                               achill$ModelID%in%meta.sub$sample_id])
#     )
#     achill.plot$chromothripsis[achill.plot$ModelID%in%
#                                  meta.sub.mut$sample_id]<-"Focal Xa loss"
#     plot.dep<-rbind(plot.dep,achill.plot)
#   }
# }
# 
# colnames(plot.dep)[colnames(plot.dep)%in%c("chromothripsis")]<-"Xa status"
# 
# ## violin plots of significant dependencies by tissue
# ggplot(plot.dep, aes(y=value, x=Gene,fill=`Xa status`)) + 
#   geom_split_violin()+
#   geom_point(data=plot.dep[plot.dep$`Xa status`%in%
#                              c("Xa gain")],
#              size=1,alpha=0.8)+
#   theme_classic()+
#   facet_wrap(~tissue+locus,scale="free_y")+
#   scale_color_manual(values=c("No Xa loss"="black",
#                               "Focal Xa loss"="black"))+
#   scale_fill_manual(values=c("No Xa loss"="#1f77b4",
#                              "Focal Xa loss"="#ff7f0e"))+
#   theme(axis.text=element_text(size=6,color="black"),
#         axis.title=element_text(size=6),
#         legend.text=element_text(size=6),
#         legend.title=element_text(size=6),
#         strip.text=element_text(size=6),
#         strip.background = element_blank())+
#   # geom_text_repel(data=test.df[test.df$qval_tau<0.1],aes(label=`Fly Symbol`),
#   #                 size=5,max.overlaps = 10)+
#   #guides(fill = guide_legend(override.aes = aes(text = "")))+
#   geom_hline(aes(yintercept=(-0.5)), colour="blue", linetype="dashed")+
#   ylab('Standardized dependency')+
#   xlab('Gene')+
#   coord_flip()
# ggsave("CCLE_dat/plots/RNAi_sig_dep_by_cohort_gistic_Xa_loss.pdf",width=3.583333,height=1.302083)
# ggsave("CCLE_dat/plots/RNAi_sig_dep_by_cohort_gistic_Xa_loss.png",width=3.583333,height=1.302083)