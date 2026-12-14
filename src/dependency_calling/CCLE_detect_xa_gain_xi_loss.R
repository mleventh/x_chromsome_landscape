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


perc.true<-function(condition,perc.test=0.99){
  n.obs<-length(condition)
  n.true<-length(which(condition))
  
  perc.success<-n.true/n.obs
  
  if(n.obs>0){
    if(perc.success>=perc.test){
      res<-TRUE
    }else{
      res<-FALSE
    }
  }else{
    res<-FALSE
  }
  return(res)
}

option_list <- parse_args(OptionParser(
  usage = "%prog [options] callstat indir outdir",
  description="filter callstat file to hets",option_list=list(
    make_option(c("-v", "--verbose"), action="store_true", default=TRUE,
                help="Print extra output [default]"),
    make_option(c("-q", "--quietly"), action="store_false",
                dest="verbose", help="Print little output"),
    make_option(c("-g", "--sex"), type="character", 
                help="sex",
                default='female'),
    make_option(c("-t", "--threshold"), type="numeric", 
                help="gain threshold",
                default=1.5),
    make_option(c("-l", "--lthresh"), type="numeric", 
                help="loss threshold",
                default=0.5))))

sex<-option_list$sex
gain.thresh<-option_list$threshold
loss.thresh<-option_list$lthresh

cohort.list<-c("CCLE_phase")

arm.dist<-data.table()
ov.pur.ploid<-data.table()
for(cohort in cohort.list){
  
  ov.pur.ploid.tmp<-fread(glue("/czdata/mleventh/TCGA_terra_metadata/{cohort}.tsv"))
  ov.pur.ploid.tmp<-ov.pur.ploid.tmp[!duplicated(ov.pur.ploid.tmp$cell_line_name_stripped)]
  ov.pur.ploid<-rbind(ov.pur.ploid,ov.pur.ploid.tmp,fill=TRUE)
  
  
  if(file.exists(paste0("/czlab/mleventh/",cohort,
                        "/AS_CN_analyze/review/recover/median_CN_by_sample_chr_armfemale.txt"))){
    female.arm<-fread(paste0("/czlab/mleventh/",cohort,
                             "/AS_CN_analyze/review/recover/median_CN_by_sample_chr_armfemale.txt"))
    female.arm$cohort<-cohort
  }else{
    female.arm<-data.table()
  }
  
  if(file.exists(paste0("/czlab/mleventh/",cohort,
                        "/AS_CN_analyze/review/recover/median_CN_by_sample_chr_armmale.txt"))){
    male.arm<-fread(paste0("/czlab/mleventh/",cohort,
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
participant.tables<-ov.pur.ploid

sex.rows<-rep("female",nrow(dat.mat.a))
sex.rows[dat.mat.a$sample_id%in%
           participant.tables$cell_line_name_stripped[
             participant.tables$sex%in%c("male")]]<-"male"

## repeat, plotting only female
dat.mat.a.fem<-dat.mat.a[dat.mat.a$sample_id%in%
                           participant.tables$cell_line_name_stripped[
                             participant.tables$sex%in%c("female","male")],]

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

## count number of aneuploidies per cohort and aggregate
autosome.order<-c("1p","1q","2p","2q","3p","3q","4p","4q","5p","5q",
                  "6p","6q","7p","7q","8p","8q","9p","9q",
                  "10p","10q","11p","11q","12p","12q","13q","14q","15q",
                  "16p","16q","17p","17q","18p","18q","19p","19q",
                  "20p","20q","21q","22q"#,"PAR1","PAR2"
)
combine.auto<-dat.mat.a.fem[,
                            4:(ncol(dat.mat.a.fem))]+dat.mat.b[dat.mat.b$sample_id%in%
                                                                 dat.mat.a.fem$sample_id,4:(ncol(dat.mat.b))]
auto.bool.gain<-round(combine.auto)>round((auto.medians.combine+auto.stdev))
auto.bool.dt<-as.data.table(auto.bool.gain)
auto.bool.dt$cohort<-dat.mat.a.fem$cohort

gain.mat.auto<-auto.bool.dt[,lapply(.SD,mean,na.rm=TRUE),by=c("cohort"),
                            .SDcols=colnames(auto.bool.dt)[
                              !colnames(auto.bool.dt)%in%c("cohort")]]

del<-TRUE

auto.bool.loss<-round(combine.auto)<round(auto.medians.combine-auto.stdev)
auto.bool.dt<-as.data.table(auto.bool.loss)
auto.bool.dt$cohort<-dat.mat.a.fem$cohort

loss.mat.auto<-auto.bool.dt[,lapply(.SD,mean,na.rm=TRUE),by=c("cohort"),
                            .SDcols=colnames(auto.bool.dt)[
                              !colnames(auto.bool.dt)%in%c("cohort")]]

combine.x<-dat.mat.X[dat.mat.X$sample_id%in%
                       dat.mat.a.fem$sample_id,c("Xap","Xaq","Xip","Xiq")]
x.bool.gain<-round(combine.x)>round(auto.medians+auto.hap.stdev)
#x.bool.gain<-combine.x>auto.medians+auto.hap.stdev
x.bool.dt.gain<-as.data.table(x.bool.gain)
x.bool.dt.gain$Xa<-x.bool.dt.gain$Xap&x.bool.dt.gain$Xaq
x.bool.dt.gain$Xi<-x.bool.dt.gain$Xip&x.bool.dt.gain$Xiq
x.bool.dt.gain$cohort<-dat.mat.a.fem$cohort
x.bool.dt.gain$sample_id<-dat.mat.a.fem$sample_id

write.table(x.bool.dt.gain[,!colnames(x.bool.dt.gain)%in%c("cohort"),with=FALSE],
            "SOLVEX_repo/CCLE/data/CCLE_x_gain_calls.txt",sep='\t',quote=F,
            row.names=F)
gain.mat.x<-x.bool.dt.gain[,lapply(.SD,mean,na.rm=TRUE),by=c("cohort"),
                      .SDcols=colnames(x.bool.dt.gain)[
                        !colnames(x.bool.dt.gain)%in%c("cohort","sample_id")]]

if(del){
  x.bool.loss<-(round(combine.x)<round(auto.medians-auto.hap.stdev))&(
    round(combine.x)==0)
}else{
  x.bool.loss<-round(combine.x)<round(auto.medians-auto.hap.stdev)
}
#x.bool.loss<-combine.x<auto.medians-auto.hap.stdev
x.bool.dt.loss<-as.data.table(x.bool.loss)
x.bool.dt.loss$cohort<-dat.mat.a.fem$cohort
x.bool.dt.loss$Xa<-x.bool.dt.loss$Xap&x.bool.dt.loss$Xaq
x.bool.dt.loss$Xi<-x.bool.dt.loss$Xip&x.bool.dt.loss$Xiq
x.bool.dt.loss$sample_id<-dat.mat.a.fem$sample_id

# write.table(x.bool.dt.loss[,!colnames(x.bool.dt.loss)%in%c("cohort"),with=FALSE],
#             "SOLVEX_repo/CCLE/data/CCLE_x_del_calls.txt",sep='\t',quote=F,
#             row.names=F)

loss.mat.x<-x.bool.dt.loss[,lapply(.SD,mean,na.rm=TRUE),by=c("cohort"),
                      .SDcols=colnames(x.bool.dt.loss)[
                        !colnames(x.bool.dt.loss)%in%c("cohort","sample_id")]]

cutoff.table<-data.table(gain.thresh=round(auto.medians+auto.hap.stdev),
                         loss.thresh=round(auto.medians-auto.hap.stdev),
                         gain.thresh.auto=round(auto.medians.combine+auto.stdev),
                         loss.thresh.auto=round(auto.medians.combine-auto.stdev),
                         sample_id=dat.mat.a.fem$sample_id)

cutoff.table.anno<-merge(cutoff.table,participant.tables[,
                                          c("cell_line_name_stripped","patient_id",
                                                            "participant","oncotree_code",
                                            "oncotree_lineage","oncotree_primary_disease",
                                            "primary_or_metastasis")],by.x="sample_id",
                         by.y="cell_line_name_stripped"
                         )

dir.create("CCLE_dat/X_phased")
# write.table(cutoff.table.anno,"CCLE_dat/X_phased/CN_cutoff_table_by_sample.txt",
#             sep='\t',quote=F,row.names=F)

cutoff.table.anno$cohort<-cutoff.table.anno$oncotree_code
cutoff.table.anno$cohort[cutoff.table.anno$oncotree_code%in%c("GB")]<-"GBM"
cutoff.table.anno$cohort[cutoff.table.anno$oncotree_code%in%c("GNOS")]<-"LGG"
cutoff.table.anno$cohort[cutoff.table.anno$oncotree_code%in%c("COAD","READ")]<-"CRC"
cutoff.table.anno$cohort[cutoff.table.anno$oncotree_code%in%c("HCC")]<-"LIHC"
cutoff.table.anno$cohort[cutoff.table.anno$oncotree_code%in%c("THAP","THFO")]<-"THCA"
cutoff.table.anno$cohort[cutoff.table.anno$oncotree_code%in%c("OS","DDCHS","FIBS","ERMS","ARMS","LMS")]<-"SARC"
cutoff.table.anno$cohort[cutoff.table.anno$oncotree_code%in%c("HCC")]<-"LIHC"
cutoff.table.anno$cohort[cutoff.table.anno$oncotree_code%in%c("HGSOC","MOV","MBOV","SOC","BTMOV",
                                                              "CCOV","EOV","SCCO")]<-"OV"
cutoff.table.anno$cohort[cutoff.table.anno$oncotree_code%in%c("CCRCC")]<-"KIRC"
cutoff.table.anno$cohort[cutoff.table.anno$oncotree_code%in%c("IHCH")]<-"CHOL"
cutoff.table.anno$cohort[cutoff.table.anno$oncotree_code%in%c("BRCA","IDC","BRCANOS","ILC")]<-"BRCA"
cutoff.table.anno$cohort[cutoff.table.anno$oncotree_code%in%c("MEL")]<-"SKCM"
cutoff.table.anno$cohort[cutoff.table.anno$oncotree_code%in%c("DSTAD","TSTAD")]<-"STAD"

n.gain.table<-as.data.frame(table(cutoff.table.anno$cohort[
  cutoff.table.anno$sample_id%in%x.bool.dt.gain$sample_id[
    which(x.bool.dt.gain$Xap|x.bool.dt.gain$Xaq)]]))
total.table<-as.data.frame(table(cutoff.table.anno$cohort))

merge.table<-merge(n.gain.table,total.table,by=c("Var1"),all=TRUE)
merge.table$perc<-merge.table$Freq.x/merge.table$Freq.y

merge.table.plot<-merge.table[!is.na(merge.table$perc)&
                                merge.table$Freq.y>=5&
                                merge.table$Var1!="",]

ggplot(merge.table.plot,
       aes(x=reorder(Var1,perc), y=perc)) + 
  geom_bar(stat="identity")+
  #geom_boxplot(outlier.size=0,coef=0) +
  # stat_summary(fun.y = mean, fun.ymin = mean, fun.ymax = mean,
  #              geom = "point", width = 0.5)+
  #stat_boxplot(geom="errorbar") + 
  theme_classic()+
  theme(axis.text=element_text(size=6,color="black"),
        axis.text.x=element_text(size=6,color="black"),
        axis.title=element_text(size=6),
        legend.text = element_text(size=6), 
        legend.title = element_text(size=6),
        strip.text = element_text(size=6))+
  scale_y_continuous(breaks=seq(0,1,by=0.1))+
  xlab("tumor type")+
  ylab("percentage of cell lines with Xa gain")+
  coord_flip()
ggsave("CCLE_dat/plots/Xa_gain_percentage.pdf",
       width=2.416667,height=1.989583)
ggsave("CCLE_dat/plots/Xa_gain_percentage.png",
       width=2.416667,height=1.989583)

n.loss.table<-as.data.frame(table(cutoff.table.anno$cohort[
  cutoff.table.anno$sample_id%in%x.bool.dt.loss$sample_id[
    which(x.bool.dt.loss$Xip|x.bool.dt.loss$Xiq)]]))
total.table<-as.data.frame(table(cutoff.table.anno$cohort))

merge.table<-merge(n.loss.table,total.table,by=c("Var1"),all=TRUE)
merge.table$perc<-merge.table$Freq.x/merge.table$Freq.y

merge.table.plot<-merge.table[!is.na(merge.table$perc)&
                                merge.table$Freq.y>=5&
                                merge.table$Var1!="",]

ggplot(merge.table.plot,
       aes(x=reorder(Var1,perc), y=perc)) + 
  geom_bar(stat="identity")+
  #geom_boxplot(outlier.size=0,coef=0) +
  # stat_summary(fun.y = mean, fun.ymin = mean, fun.ymax = mean,
  #              geom = "point", width = 0.5)+
  #stat_boxplot(geom="errorbar") + 
  theme_classic()+
  theme(axis.text=element_text(size=6,color="black"),
        axis.text.x=element_text(size=6,color="black"),
        axis.title=element_text(size=6),
        legend.text = element_text(size=6), 
        legend.title = element_text(size=6),
        strip.text = element_text(size=6))+
  scale_y_continuous(breaks=seq(0,1,by=0.1))+
  xlab("tumor type")+
  ylab("percentage of cell lines with Xi loss")+
  coord_flip()
ggsave("CCLE_dat/plots/Xi_del_percentage.pdf",
       width=2.416667,height=1.989583)
ggsave("CCLE_dat/plots/Xi_del_percentage.png",
       width=2.416667,height=1.989583)

## NOTE: HCC95 and L363 are the only real arm-level Xa losses
achill<-fread("CCLE_dat/6_9_crisprdat/CRISPRGeneEffect.csv",sep=",",header=T,stringsAsFactors=F)

achilna<-colSums(is.na(achill))
colnames(achill)[1]<-"ModelID"
colnames(achill)<-gsub(" \\([0-9]+\\)","",colnames(achill))

metadata<-cutoff.table.anno

## test for significant dependencies associated with Xa gain by lineage
# for(tissue in unique(metadata$oncotree_lineage[metadata$sample_id%in%
#                                                x.bool.dt.gain$sample_id[
#                                                  which(x.bool.dt.gain$Xap|
#                                                        x.bool.dt.gain$Xaq)
#                                                ]])){
#   print(tissue)
#   stat.df<-data.table()
#   meta.sub<-metadata[metadata$oncotree_lineage%in%c(tissue)
#     ]
#   
#   meta.sub.mut<-metadata[metadata$oncotree_lineage%in%c(tissue)&
#                            metadata$sample_id%in%
#                            x.bool.dt.gain$sample_id[
#                              which(x.bool.dt.gain$Xap|
#                                      x.bool.dt.gain$Xaq)
#                            ]]
#   
#   meta.sub.wt<-metadata[metadata$oncotree_lineage%in%c(tissue)&
#                            metadata$sample_id%in%
#                            x.bool.dt.gain$sample_id[
#                              which(!x.bool.dt.gain$Xap&
#                                      !x.bool.dt.gain$Xaq)
#                            ]]
#   
#   achill.mut<-achill[achill$ModelID%in%meta.sub.mut$participant,]
#   achill.wt<- achill[achill$ModelID%in%meta.sub$participant&
#                        !achill$ModelID%in%meta.sub.mut$participant,]
#   
#   for(gene in colnames(achill)[2:ncol(achill)]){
#     if(nrow(achill.mut)>=3&nrow(achill.wt)>=3){
#       
#       sub.mut<-achill.mut[!is.na(achill.mut[[gene]]),]
#       sub.wt<-achill.wt[!is.na(achill.wt[[gene]]),]
#       
#       n.essential<-length(which(achill.mut[,gene,with=FALSE]<(-0.5)))
#       
#       if(nrow(sub.mut)>=3&nrow(sub.wt)>=3){
#         p.value<-tryCatch(t.test(as.numeric(unlist(achill.mut[,gene,with=FALSE])),
#                                  as.numeric(unlist(achill.wt[,gene,with=FALSE])),
#                                  var.equal=FALSE)$p.value,
#                           error=function(e){1})
#         
#         temp.stat<-data.table(lineage=tissue,geneID=gene,
#                               p_val=p.value,fold_change=NA,
#                               mut_avg=mean(as.numeric(achill.mut[[gene]]),na.rm=TRUE),
#                               wt_avg=mean(as.numeric(achill.wt[[gene]]),na.rm=TRUE),
#                               percent_essential=n.essential/nrow(achill.mut)
#         )
#         
#         stat.df<-rbind(stat.df,temp.stat)
#       }
#       
#     }else{
#       
#       temp.stat<-data.table(lineage=tissue,geneID=gene,
#                             p_val=1,fold_change=0,
#                             mut_avg=mean(as.numeric(achill.mut[[gene]]),na.rm=TRUE),
#                             wt_avg=mean(as.numeric(achill.wt[[gene]]),na.rm=TRUE),
#                             percent_essential=0
#       )
#       
#       stat.df<-rbind(stat.df,temp.stat)
#     }
#   }
#   
#   stat.df$qval<-p.adjust(stat.df$p_val,method="fdr")
#   print(stat.df[stat.df$qval<0.1])
#   
#   tissue.name<-gsub("\\/|\\s","_",tissue)
#   write.table(stat.df,paste0("CCLE_dat/sig_dependencies/CRISPR/X_phased/",tissue.name,
#                              "_Xa_gain_sig_retest.txt"),sep='\t',quote=F,row.names=F)
# }
# 
# celltypes<-c("Bowel","Lung","Lymphoid",
#                            "Esophagus_Stomach","Skin")
# ## perform pathway enrichemnts for significant dependencies in Bowel,Lung,Lymphoid,Esoph/Stomach (gprofiler)
# # library(gprofiler2)
# # 
# # celltypes<-c("Bowel","Lung","Lymphoid",
# #              "Esophagus_Stomach","Skin")
# # 
# # for(ct in celltypes){
# #   
# #   sig.dep<-fread(paste0("CCLE_dat/sig_dependencies/CRISPR/X_phased/",ct,
# #                         "_Xa_gain_sig.txt"))
# #   
# #   if(length(which(sig.dep$qval<0.1&
# #                   sig.dep$percent_essential>0))){
# #     gostres <- gost(query = sig.dep$geneID[sig.dep$qval<0.1&
# #                                              sig.dep$percent_essential>0.5],
# #                     organism = "hsapiens", ordered_query = FALSE,
# #                     multi_query = FALSE, significant = TRUE, exclude_iea = FALSE,
# #                     measure_underrepresentation = FALSE, evcodes = TRUE,
# #                     user_threshold = 0.05,correction="g_SCS",
# #                     domain_scope = "annotated",
# #                     numeric_ns = "", as_short_link = FALSE)
# #     
# #     res<-gostres$result
# #     
# #     if(!is.null(res)){
# #       enrich.sig<-res[res$term_size<500&res$intersection_size>2,]
# #       
# #       if(nrow(enrich.sig)>0){
# #         print(ct)
# #         enrich.sig$overlaps<-unlist(enrich.sig$intersection)
# #         
# #         write.table(enrich.sig[,c("term_name","source","p_value","term_size",
# #                                   "intersection_size","overlaps")],
# #                     paste0("CCLE_dat/sig_dependencies/CRISPR/X_phased/pathway_enrichments/",
# #                            ct,"_Xa_gain_enriched_pathways_strict_retest.txt"),
# #                     sep='\t',quote=F,row.names=F)
# #       }
# #     }
# #   }
# # }
# 
# ## plot violin plots of significant dependencies for chromothripsis cells
# sub.dep<-data.table()
# plot.dep<-data.table()
# 
# for(ct in celltypes){
#   sig.dep<-fread(paste0("CCLE_dat/sig_dependencies/CRISPR/X_phased/",
#                         ct,"_Xa_gain_sig.txt"))
#   
#   sig.ess<-sig.dep[sig.dep$qval<0.1&
#                      sig.dep$percent_essential>0.5,]
#   
#   sub.dep<-rbind(sub.dep,sig.ess)
#   
#   meta.sub<-metadata[metadata$oncotree_lineage%in%c(ct,"Esophagus/Stomach")]
#   
#   meta.sub.mut<-metadata[metadata$oncotree_lineage%in%c(ct,"Esophagus/Stomach")&
#                            metadata$sample_id%in%x.bool.dt.gain$sample_id[
#                              which(x.bool.dt.gain$Xap|
#                                      x.bool.dt.gain$Xaq)
#                            ]]
#   
#   for(subgene in sig.ess$geneID){
#     achill.plot<-data.table(Gene=subgene,
#                             value=unlist(achill[
#                               achill$ModelID%in%meta.sub$participant,
#                               colnames(achill)%in%
#                                 subgene,with=FALSE]),
#                             tissue=ct,
#                             chromothripsis="No Xa gain",
#                             ModelID=unlist(achill$ModelID[
#                               achill$ModelID%in%meta.sub$participant])
#     )
#     achill.plot$chromothripsis[achill.plot$ModelID%in%
#                                  meta.sub.mut$participant]<-"Xa gain"
#     plot.dep<-rbind(plot.dep,achill.plot)
#   }
# }
# 
# ## enriched pathways across tissues
# # gostres <- gost(query = sub.dep$geneID,
# #                 organism = "hsapiens", ordered_query = FALSE,
# #                 multi_query = FALSE, significant = TRUE, exclude_iea = FALSE,
# #                 measure_underrepresentation = FALSE, evcodes = TRUE,
# #                 user_threshold = 0.05,correction="g_SCS",
# #                 domain_scope = "annotated",
# #                 numeric_ns = "", as_short_link = FALSE)
# # 
# # res<-gostres$result
# # 
# # if(!is.null(res)){
# #   enrich.sig<-res[res$term_size<500&res$intersection_size>2,]
# # }
# 
# colnames(plot.dep)[colnames(plot.dep)%in%c("chromothripsis")]<-"Xa status"
# 
# ## violin plots of significant dependencies by tissue
# ggplot(plot.dep, aes(y=value, x=Gene,fill=`Xa status`)) + 
#   #geom_split_violin()+
#   geom_boxplot(outlier=FALSE,outlier.shape = NA)+
#   geom_point(data=plot.dep[plot.dep$`Xa status`%in%
#                              c("Xa gain")],
#              size=1,alpha=0.8)+
#   theme_classic()+
#   facet_wrap(~tissue,scale="free_y")+
#   scale_color_manual(values=c("No Xa gain"="black",
#                               "Xa gain"="black"))+
#   scale_fill_manual(values=c("No Xa gain"="#1f77b4",
#                               "Xa gain"="#ff7f0e"))+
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
# ggsave("CCLE_dat/plots/sig_dep_by_tissue_Xa_gain_retest.pdf",width=5.750000,height=5.57)
# ggsave("CCLE_dat/plots/sig_dep_by_tissue_Xa_gain_retest.png",width=5.750000,height=5.57)
# 
# 
# ## plot pathway enrichment
# # pathway.plot.dt<-fread(paste0("CCLE_dat/sig_dependencies/CRISPR/X_phased/pathway_enrichments/",
# #                                                        "Skin","_Xa_gain_enriched_pathways_strict.txt"))
# # 
# # ggplot(pathway.plot.dt, aes(y=-log10(p_value), x=reorder(term_name,(-log10(p_value))))) + 
# #   geom_bar(stat="identity")+
# #   theme_classic()+
# #   theme(axis.text=element_text(size=6,color="black"),
# #         axis.title=element_text(size=6),
# #         legend.text=element_text(size=6),
# #         legend.title=element_text(size=6),
# #         strip.text=element_text(size=6),
# #         strip.background = element_blank())+
# #   ylab('negative log10 p-value')+
# #   xlab('pathway')+
# #   coord_flip()
# # ggsave("CCLE_dat/plots/skin_enriched_pathways_xa_gain.pdf",width=3.114583,height=1.093750)
# # ggsave("CCLE_dat/plots/skin_enriched_pathways_xa_gain.png",width=3.114583,height=1.093750)
# # 
# # gencode<-fread("/czdata/References/GRCh38/gencode/gencode.v25.annotation.gtf")
# # 
# # colnames(gencode)[c(1,4,5)]<-c("chr","start","end")
# # gencode$gene_name<-gsub(
# #   'gene_name \\\"|\\"',"",
# #   stringr::str_extract(gencode$V9,
# #               'gene_name \\"[0-9A-Za-z-\\.]+'))
# # 
# # unique(plot.dep$Gene[plot.dep$Gene%in%gencode$gene_name[
# #            gencode$chr%in%c("chrX")]])
# 
# 
# ## first reassign Xi loss to everything but HCC95 and L363
# x.bool.dt.loss[which((Xap|Xaq)&
#               !x.bool.dt.loss$sample_id%in%c("HCC95","L363")),
#               c("Xip","Xiq","Xi")]<-TRUE
# 
# for(tissue in unique(metadata$oncotree_lineage[metadata$sample_id%in%
#                                                x.bool.dt.loss$sample_id[
#                                                  which(x.bool.dt.loss$Xip|
#                                                        x.bool.dt.loss$Xiq)
#                                                ]])){
#   print(tissue)
#   stat.df<-data.table()
#   meta.sub<-metadata[metadata$oncotree_lineage%in%c(tissue)
#                      ]
#   
#   if(del){
#     meta.sub.mut<-metadata[metadata$oncotree_lineage%in%c(tissue)&
#                              metadata$sample_id%in%
#                              x.bool.dt.loss$sample_id[
#                                which(x.bool.dt.loss$Xip&
#                                        x.bool.dt.loss$Xiq)
#                              ]]
#     
#     meta.sub.wt<-metadata[metadata$oncotree_lineage%in%c(tissue)&
#                              metadata$sample_id%in%
#                              x.bool.dt.loss$sample_id[
#                                which(!x.bool.dt.loss$Xip|
#                                        !x.bool.dt.loss$Xiq)
#                              ]]
#     
#     achill.mut<-achill[achill$ModelID%in%meta.sub.mut$participant,]
#     achill.wt<- achill[achill$ModelID%in%meta.sub.wt$participant,]
#   }else{
#     meta.sub.mut<-metadata[metadata$oncotree_lineage%in%c(tissue)&
#                              metadata$sample_id%in%
#                              x.bool.dt.loss$sample_id[
#                                which(x.bool.dt.loss$Xip|
#                                        x.bool.dt.loss$Xiq)
#                              ]]
#     
#     achill.mut<-achill[achill$ModelID%in%meta.sub.mut$participant,]
#     achill.wt<- achill[achill$ModelID%in%meta.sub$participant&
#                          !achill$ModelID%in%meta.sub.mut$participant,]
#   }
#   for(gene in colnames(achill)[2:ncol(achill)]){
#     if(nrow(achill.mut)>=3&nrow(achill.wt)>=3){
#       
#       sub.mut<-achill.mut[!is.na(achill.mut[[gene]]),]
#       sub.wt<-achill.wt[!is.na(achill.wt[[gene]]),]
#       
#       n.essential<-length(which(achill.mut[,gene,with=FALSE]<(-0.5)))
#       
#       if(nrow(sub.mut)>=3&nrow(sub.wt)>=3){
#         p.value<-tryCatch(t.test(as.numeric(unlist(achill.mut[,gene,with=FALSE])),
#                                  as.numeric(unlist(achill.wt[,gene,with=FALSE])),
#                                  #alternative="less",
#                                  na.action=na.omit,
#                                  var.equal=FALSE)$p.value,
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
#       }
#       
#     }else{
#       
#       temp.stat<-data.table(lineage=tissue,geneID=gene,
#                             p_val=1,fold_change=0,
#                             mut_avg=mean(as.numeric(achill.mut[[gene]]),na.rm=TRUE),
#                             wt_avg=mean(as.numeric(achill.wt[[gene]]),na.rm=TRUE),
#                             percent_essential=0
#       )
#       
#       stat.df<-rbind(stat.df,temp.stat)
#     }
#   }
#   
#   stat.df$qval<-p.adjust(stat.df$p_val,method="fdr")
#   print(stat.df[stat.df$qval<0.1])
#   
#   tissue.name<-gsub("\\/|\\s","_",tissue)
#   write.table(stat.df,paste0("CCLE_dat/sig_dependencies/CRISPR/X_phased/",tissue.name,
#                              "_Xi_del_sig_retest.txt"),sep='\t',quote=F,row.names=F)
# }
# 
# ## perform pathway enrichemnts for significant dependencies in Bowel,Lung,Lymphoid,Esoph/Stomach (gprofiler)
# # library(gprofiler2)
# # 
# # # celltypes<-c("Myeloid","Lung","Lymphoid",
# # #              "Pancreas",
# # #              "CNS_Brain")
# # 
# # celltypes<-c("Ovary_Fallopian_Tube")
# # 
# # for(ct in celltypes){
# #   
# #   sig.dep<-fread(paste0("CCLE_dat/sig_dependencies/CRISPR/X_phased/",ct,
# #                         "_Xi_del_sig.txt"))
# #   
# #   if(length(which(sig.dep$qval<0.1&
# #                   sig.dep$percent_essential>0))){
# #     gostres <- gost(query = sig.dep$geneID[sig.dep$qval<0.1&
# #                                              sig.dep$percent_essential>0.5],
# #                     organism = "hsapiens", ordered_query = FALSE,
# #                     multi_query = FALSE, significant = TRUE, exclude_iea = FALSE,
# #                     measure_underrepresentation = FALSE, evcodes = TRUE,
# #                     user_threshold = 0.05,correction="g_SCS",
# #                     domain_scope = "annotated",
# #                     numeric_ns = "", as_short_link = FALSE)
# #     
# #     res<-gostres$result
# #     
# #     if(!is.null(res)){
# #       enrich.sig<-res[res$term_size<500&res$intersection_size>2,]
# #       
# #       if(nrow(enrich.sig)>0){
# #         print(ct)
# #         enrich.sig$overlaps<-unlist(enrich.sig$intersection)
# #         
# #         write.table(enrich.sig[,c("term_name","source","p_value","term_size",
# #                                   "intersection_size","overlaps")],
# #                     paste0("CCLE_dat/sig_dependencies/CRISPR/X_phased/pathway_enrichments/",
# #                            ct,"_Xi_del_enriched_pathways_strict.txt"),
# #                     sep='\t',quote=F,row.names=F)
# #       }
# #     }
# #   }
# # }
# 
# celltypes<-c("Ovary_Fallopian_Tube")
# ## plot violin plots of significant dependencies for chromothripsis cells
# sub.dep<-data.table()
# plot.dep<-data.table()
# 
# for(ct in celltypes){
#   sig.dep<-fread(paste0("CCLE_dat/sig_dependencies/CRISPR/X_phased/",
#                         ct,"_Xi_del_sig_retest.txt"))
#   
#   sig.ess<-sig.dep[sig.dep$qval<0.1&
#                      sig.dep$percent_essential>0.5,]
#   
#   sub.dep<-rbind(sub.dep,sig.ess)
#   
#   ct<-sub("_","/",ct)
#   ct<-gsub("_"," ",ct)
#   meta.sub<-metadata[metadata$oncotree_lineage%in%c(ct)]
#   
#   
#   if(del){
#     meta.sub.mut<-metadata[metadata$oncotree_lineage%in%c(ct)&
#                              metadata$sample_id%in%x.bool.dt.loss$sample_id[
#                                which(x.bool.dt.loss$Xip&
#                                        x.bool.dt.loss$Xiq)
#                              ]]
#     meta.sub.wt<-metadata[metadata$oncotree_lineage%in%c(ct)&
#                              metadata$sample_id%in%x.bool.dt.loss$sample_id[
#                                which(!x.bool.dt.loss$Xip|
#                                        !x.bool.dt.loss$Xiq)
#                              ]]
#   }else{
#     meta.sub.mut<-metadata[metadata$oncotree_lineage%in%c(ct)&
#                              metadata$sample_id%in%x.bool.dt.loss$sample_id[
#                                which(x.bool.dt.loss$Xip|
#                                        x.bool.dt.loss$Xiq)
#                              ]]
#     meta.sub.wt<-metadata[metadata$oncotree_lineage%in%c(ct)&
#                              !metadata$sample_id%in%x.bool.dt.loss$sample_id[
#                                which(x.bool.dt.loss$Xip|
#                                        x.bool.dt.loss$Xiq)
#                              ]]
#   }
#   
#   for(subgene in sig.ess$geneID){
#     achill.plot<-data.table(Gene=subgene,
#                             value=unlist(achill[
#                               achill$ModelID%in%meta.sub$participant,
#                               colnames(achill)%in%
#                                 subgene,with=FALSE]),
#                             tissue=ct,
#                             chromothripsis="No Xi loss",
#                             ModelID=unlist(achill$ModelID[
#                               achill$ModelID%in%meta.sub$participant])
#     )
#     achill.plot$chromothripsis[achill.plot$ModelID%in%
#                                  meta.sub.mut$participant]<-"Xi loss"
#     plot.dep<-rbind(plot.dep,achill.plot)
#   }
# }
# 
# ## enriched pathways across tissues
# # gostres <- gost(query = sub.dep$geneID,
# #                 organism = "hsapiens", ordered_query = FALSE,
# #                 multi_query = FALSE, significant = TRUE, exclude_iea = FALSE,
# #                 measure_underrepresentation = FALSE, evcodes = TRUE,
# #                 user_threshold = 0.05,correction="g_SCS",
# #                 domain_scope = "annotated",
# #                 numeric_ns = "", as_short_link = FALSE)
# # 
# # res<-gostres$result
# # 
# # if(!is.null(res)){
# #   enrich.sig<-res[res$term_size<500&res$intersection_size>2,]
# # }
# 
# colnames(plot.dep)[colnames(plot.dep)%in%c("chromothripsis")]<-"Xi status"
# 
# ## violin plots of significant dependencies by tissue
# ggplot(plot.dep, aes(y=value, x=Gene,fill=`Xi status`)) + 
#   geom_split_violin()+
#   geom_point(data=plot.dep[plot.dep$`Xi status`%in%
#                              c("Xi loss")],
#              size=1,alpha=0.8)+
#   theme_classic()+
#   facet_wrap(~tissue,scale="free_y")+
#   scale_color_manual(values=c("No Xi loss"="black",
#                               "Xi loss"="black"))+
#   scale_fill_manual(values=c("No Xi loss"="#1f77b4",
#                              "Xi loss"="#ff7f0e"))+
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
# ggsave("CCLE_dat/plots/sig_dep_by_tissue_Xi_del_retest.pdf",width=2.625000,height=1.229167)
# ggsave("CCLE_dat/plots/sig_dep_by_tissue_Xi_del_retest.png",width=2.625000,height=1.229167)
# 
# 
# ## plot pathway enrichment
# 
# ## check if just Xiq loss
# for(tissue in unique(metadata$oncotree_lineage[metadata$sample_id%in%
#                                                x.bool.dt.loss$sample_id[
#                                                  which(x.bool.dt.loss$Xiq)
#                                                ]])){
#   print(tissue)
#   stat.df<-data.table()
#   meta.sub<-metadata[metadata$oncotree_lineage%in%c(tissue)]
#   
#   meta.sub.mut<-metadata[metadata$oncotree_lineage%in%c(tissue)&
#                            metadata$sample_id%in%
#                            x.bool.dt.loss$sample_id[
#                              which(
#                                      x.bool.dt.loss$Xiq)
#                            ]]
#   
#   achill.mut<-achill[achill$ModelID%in%meta.sub.mut$participant,]
#   achill.wt<- achill[achill$ModelID%in%meta.sub$participant&
#                        !achill$ModelID%in%meta.sub.mut$participant,]
#   for(gene in colnames(achill)[2:ncol(achill)]){
#     if(nrow(achill.mut)>=3&nrow(achill.wt)>=3){
#       sub.mut<-achill.mut[!is.na(achill.mut[[gene]]),]
#       sub.wt<-achill.wt[!is.na(achill.wt[[gene]]),]
#       
#       n.essential<-length(which(achill.mut[,gene,with=FALSE]<(-0.5)))
#       
#       if(nrow(sub.mut)>=3&nrow(sub.wt)>=3){
#         p.value<-tryCatch(t.test(as.numeric(unlist(achill.mut[,gene,with=FALSE])),
#                                  as.numeric(unlist(achill.wt[,gene,with=FALSE])),
#                                  varna.action=na.omit)$p.value,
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
#       }else{
#         
#         temp.stat<-data.table(lineage=tissue,geneID=gene,
#                               p_val=1,fold_change=0,
#                               mut_avg=mean(as.numeric(achill.mut[[gene]]),na.rm=TRUE),
#                               wt_avg=mean(as.numeric(achill.wt[[gene]]),na.rm=TRUE),
#                               percent_essential=0
#         )
#         
#         stat.df<-rbind(stat.df,temp.stat)
#       }
#     }
#   }
#   
#   stat.df$qval<-p.adjust(stat.df$p_val,method="fdr")
#   print(stat.df[stat.df$qval<0.1])
#   
#   tissue.name<-gsub("\\/|\\s","_",tissue)
#   write.table(stat.df,paste0("CCLE_dat/sig_dependencies/CRISPR/X_phased/",tissue.name,
#                              "_Xiq_loss_sig_retest.txt"),sep='\t',quote=F,row.names=F)
# }
# 
# ## perform pathway enrichemnts for significant dependencies in Bowel,Lung,Lymphoid,Esoph/Stomach (gprofiler)
# #library(gprofiler2)
# 
# celltypes<-c("Myeloid","Lung","Lymphoid",
#              "Pancreas","CNS_Brain")
# 
# # for(ct in celltypes){
# #   
# #   sig.dep<-fread(paste0("CCLE_dat/sig_dependencies/CRISPR/X_phased/",ct,
# #                         "_Xiq_loss_sig.txt"))
# #   
# #   if(length(which(sig.dep$qval<0.1&
# #                   sig.dep$percent_essential>0))){
# #     gostres <- gost(query = sig.dep$geneID[sig.dep$qval<0.1&
# #                                              sig.dep$percent_essential>0.5],
# #                     organism = "hsapiens", ordered_query = FALSE,
# #                     multi_query = FALSE, significant = TRUE, exclude_iea = FALSE,
# #                     measure_underrepresentation = FALSE, evcodes = TRUE,
# #                     user_threshold = 0.05,correction="g_SCS",
# #                     domain_scope = "annotated",
# #                     numeric_ns = "", as_short_link = FALSE)
# #     
# #     res<-gostres$result
# #     
# #     if(!is.null(res)){
# #       enrich.sig<-res[res$term_size<500&res$intersection_size>2,]
# #       
# #       if(nrow(enrich.sig)>0){
# #         print(ct)
# #         enrich.sig$overlaps<-unlist(enrich.sig$intersection)
# #         
# #         write.table(enrich.sig[,c("term_name","source","p_value","term_size",
# #                                   "intersection_size","overlaps")],
# #                     paste0("CCLE_dat/sig_dependencies/CRISPR/X_phased/pathway_enrichments/",
# #                            ct,"_Xiq_loss_enriched_pathways_strict.txt"),
# #                     sep='\t',quote=F,row.names=F)
# #       }
# #     }
# #   }
# # }
# 
# ## plot violin plots of significant dependencies for chromothripsis cells
# sub.dep<-data.table()
# plot.dep<-data.table()
# 
# for(ct in celltypes){
#   sig.dep<-fread(paste0("CCLE_dat/sig_dependencies/CRISPR/X_phased/",
#                         ct,"_Xiq_loss_sig.txt"))
#   
#   sig.ess<-sig.dep[sig.dep$qval<0.1&
#                      sig.dep$percent_essential>0.5,]
#   
#   sub.dep<-rbind(sub.dep,sig.ess)
#   
#   meta.sub<-metadata[metadata$oncotree_lineage%in%c(ct)]
#   
#   if(ct%in%c("CNS_Brain")){
#     meta.sub<-metadata[metadata$oncotree_lineage%in%c("CNS/Brain")]
#   }
#   
#   meta.sub.mut<-metadata[metadata$oncotree_lineage%in%c(ct)&
#                            metadata$sample_id%in%x.bool.dt.loss$sample_id[
#                              which(x.bool.dt.loss$Xiq)
#                            ]]
#   
#   if(ct%in%c("CNS_Brain")){
#     meta.sub.mut<-metadata[metadata$oncotree_lineage%in%c("CNS/Brain")&
#                              metadata$sample_id%in%x.bool.dt.loss$sample_id[
#                                which(x.bool.dt.loss$Xiq)
#                              ]]
#   }
#   
#   for(subgene in sig.ess$geneID){
#     achill.plot<-data.table(Gene=subgene,
#                             value=unlist(achill[
#                               achill$ModelID%in%meta.sub$participant,
#                               colnames(achill)%in%
#                                 subgene,with=FALSE]),
#                             tissue=ct,
#                             chromothripsis="No Xiq loss",
#                             ModelID=unlist(achill$ModelID[
#                               achill$ModelID%in%meta.sub$participant])
#     )
#     achill.plot$chromothripsis[achill.plot$ModelID%in%
#                                  meta.sub.mut$participant]<-"Xiq loss"
#     plot.dep<-rbind(plot.dep,achill.plot)
#   }
# }
# 
# ## enriched pathways across tissues
# # gostres <- gost(query = sub.dep$geneID,
# #                 organism = "hsapiens", ordered_query = FALSE,
# #                 multi_query = FALSE, significant = TRUE, exclude_iea = FALSE,
# #                 measure_underrepresentation = FALSE, evcodes = TRUE,
# #                 user_threshold = 0.05,correction="g_SCS",
# #                 domain_scope = "annotated",
# #                 numeric_ns = "", as_short_link = FALSE)
# # 
# # res<-gostres$result
# # 
# # if(!is.null(res)){
# #   enrich.sig<-res[res$term_size<500&res$intersection_size>2,]
# # }
# 
# colnames(plot.dep)[colnames(plot.dep)%in%c("chromothripsis")]<-"Xiq status"
# 
# ## violin plots of significant dependencies by tissue
# ggplot(plot.dep, aes(y=value, x=Gene,fill=`Xiq status`)) + 
#   #geom_split_violin()+
#   geom_boxplot(outliers=FALSE,outlier.shape=NA)+
#   geom_point(data=plot.dep[plot.dep$`Xiq status`%in%
#                              c("Xiq loss")],
#              size=1,alpha=0.8)+
#   theme_classic()+
#   facet_wrap(~tissue,scale="free_y")+
#   scale_color_manual(values=c("No Xiq loss"="black",
#                               "Xiq loss"="black"))+
#   scale_fill_manual(values=c("No Xiq loss"="#1f77b4",
#                              "Xiq loss"="#ff7f0e"))+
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
# ggsave("CCLE_dat/plots/sig_dep_by_tissue_Xiq_loss_retest.pdf",width=5.01,height=5.57)
# ggsave("CCLE_dat/plots/sig_dep_by_tissue_Xiq_loss_retest.png",width=5.01,height=5.57)
# 
# ################################
# ###############################
# ### repeat everything by cohort
for(tissue in unique(metadata$cohort[metadata$sample_id%in%
                                               x.bool.dt.gain$sample_id[
                                                 which(x.bool.dt.gain$Xap|
                                                       x.bool.dt.gain$Xaq)
                                               ]])){
  print(tissue)
  stat.df<-data.table()
  meta.sub<-metadata[metadata$cohort%in%c(tissue)]

  meta.sub.mut<-metadata[metadata$cohort%in%c(tissue)&
                           metadata$sample_id%in%
                           x.bool.dt.gain$sample_id[
                             which(x.bool.dt.gain$Xap|
                                     x.bool.dt.gain$Xaq)
                           ]]

  achill.mut<-achill[achill$ModelID%in%meta.sub.mut$participant,]
  achill.wt<- achill[achill$ModelID%in%meta.sub$participant&
                       !achill$ModelID%in%meta.sub.mut$participant,]
  if(nrow(achill.mut)>=3&nrow(achill.wt)>=3){
    for(gene in colnames(achill)[2:ncol(achill)]){
      sub.mut<-achill.mut[!is.na(achill.mut[[gene]]),]
      sub.wt<-achill.wt[!is.na(achill.wt[[gene]]),]

      n.essential<-length(which(achill.mut[,gene,with=FALSE]<(-0.5)))

      if(nrow(sub.mut)>=3&nrow(sub.wt)>=3){

        p.value<-tryCatch(t.test(as.numeric(unlist(achill.mut[,gene,with=FALSE])),
                                 as.numeric(unlist(achill.wt[,gene,with=FALSE])),
                                 var.equal=FALSE,na.action=na.omit)$p.value,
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
    write.table(stat.df,paste0("CCLE_dat/sig_dependencies/CRISPR/X_phased/",tissue.name,
                               "_Xa_gain_sig_cohort_retest.txt"),sep='\t',quote=F,row.names=F)
  }
}

## perform pathway enrichemnts for significant dependencies in Bowel,Lung,Lymphoid,Esoph/Stomach (gprofiler)
library(gprofiler2)

celltypes<-c("CRC","SKCM","STAD")

# for(ct in celltypes){
#
#   sig.dep<-fread(paste0("CCLE_dat/sig_dependencies/CRISPR/X_phased/",ct,
#                         "_Xa_gain_sig_cohort.txt"))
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
#                     paste0("CCLE_dat/sig_dependencies/CRISPR/X_phased/pathway_enrichments/",
#                            ct,"_Xa_gain_enriched_pathways_strict_cohort.txt"),
#                     sep='\t',quote=F,row.names=F)
#       }
#     }
#   }
# }

## plot violin plots of significant dependencies for chromothripsis cells
sub.dep<-data.table()
plot.dep<-data.table()

for(ct in celltypes){
  sig.dep<-fread(paste0("CCLE_dat/sig_dependencies/CRISPR/X_phased/",
                        ct,"_Xa_gain_sig_cohort_retest.txt"))

  sig.ess<-sig.dep[sig.dep$qval<0.1&
                     sig.dep$percent_essential>0.5,]

  #sig.ess<-sig.dep[sig.dep$geneID%in%c("OGDH"),]

  sub.dep<-rbind(sub.dep,sig.ess)

  meta.sub<-metadata[metadata$cohort%in%c(ct)]

  meta.sub.mut<-metadata[metadata$cohort%in%c(ct)&
                           metadata$sample_id%in%x.bool.dt.gain$sample_id[
                             which(x.bool.dt.gain$Xap|
                                     x.bool.dt.gain$Xaq)
                           ]]

  for(subgene in sig.ess$geneID){
    achill.plot<-data.table(Gene=subgene,
                            value=unlist(achill[
                              achill$ModelID%in%meta.sub$participant,
                              colnames(achill)%in%
                                subgene,with=FALSE]),
                            tissue=ct,
                            chromothripsis="No Xa gain",
                            ModelID=unlist(achill$ModelID[
                              achill$ModelID%in%meta.sub$participant])
    )
    achill.plot$chromothripsis[achill.plot$ModelID%in%
                                 meta.sub.mut$participant]<-"Xa gain"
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
#
colnames(plot.dep)[colnames(plot.dep)%in%c("chromothripsis")]<-"Xa status"

## violin plots of significant dependencies by tissue
ggplot(plot.dep, aes(y=value, x=Gene,fill=`Xa status`)) +
  geom_boxplot(outliers=FALSE,outlier.shape=NA)+
  geom_point(data=plot.dep[plot.dep$`Xa status`%in%
                             c("Xa gain")],
             size=1,alpha=0.8)+
  theme_classic()+
  facet_wrap(~tissue,scale="free_y")+
  scale_color_manual(values=c("No Xa gain"="black",
                              "Xa gain"="black"))+
  scale_fill_manual(values=c("No Xa gain"="#1f77b4",
                             "Xa gain"="#ff7f0e"))+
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
# ggsave("CCLE_dat/plots/sig_dep_by_cohort_Xa_gain.pdf",width=5.01,height=5.166667)
# ggsave("CCLE_dat/plots/sig_dep_by_cohort_Xa_gain.png",width=5.01,height=5.166667)
ggsave("CCLE_dat/plots/sig_dep_by_cohort_Xa_gain_retest.pdf",width=2.625000,height=1.229167)
ggsave("CCLE_dat/plots/sig_dep_by_cohort_Xa_gain_retest.png",width=2.625000,height=1.229167)

## plot pathway enrichment
# pathway.plot.dt<-fread(paste0("CCLE_dat/sig_dependencies/CRISPR/X_phased/pathway_enrichments/",
#                               "SKCM","_Xa_gain_enriched_pathways_strict_cohort.txt"))
# 
# ggplot(pathway.plot.dt, aes(y=-log10(p_value), x=reorder(term_name,(-log10(p_value))))) + 
#   geom_bar(stat="identity")+
#   theme_classic()+
#   theme(axis.text=element_text(size=6,color="black"),
#         axis.title=element_text(size=6),
#         legend.text=element_text(size=6),
#         legend.title=element_text(size=6),
#         strip.text=element_text(size=6),
#         strip.background = element_blank())+
#   ylab('negative log10 p-value')+
#   xlab('pathway')+
#   coord_flip()
# ggsave("CCLE_dat/plots/SKCM_enriched_pathways_xa_gain.pdf",width=3.114583,height=1.093750)
# ggsave("CCLE_dat/plots/SKCM_enriched_pathways_xa_gain.png",width=3.114583,height=1.093750)
# 
# gencode<-fread("/czdata/References/GRCh38/gencode/gencode.v25.annotation.gtf")
# 
# colnames(gencode)[c(1,4,5)]<-c("chr","start","end")
# gencode$gene_name<-gsub(
#   'gene_name \\\"|\\"',"",
#   stringr::str_extract(gencode$V9,
#                        'gene_name \\"[0-9A-Za-z-\\.]+'))
# 
# unique(plot.dep$Gene[plot.dep$Gene%in%gencode$gene_name[
#   gencode$chr%in%c("chrX")]])


## first reassign Xi loss to everything but HCC95 and L363
x.bool.dt.loss[which((Xap|Xaq)&
                       !x.bool.dt.loss$sample_id%in%c("HCC95","L363")),
               c("Xip","Xiq","Xi")]<-TRUE

for(tissue in unique(metadata$cohort[metadata$sample_id%in%
                                               x.bool.dt.loss$sample_id[
                                                 which(x.bool.dt.loss$Xip|
                                                       x.bool.dt.loss$Xiq)
                                               ]])){
  print(tissue)
  stat.df<-data.table()
  meta.sub<-metadata[metadata$cohort%in%c(tissue)]
  
  if(del){
    meta.sub.mut<-metadata[metadata$cohort%in%c(tissue)&
                             metadata$sample_id%in%
                             x.bool.dt.loss$sample_id[
                               which(x.bool.dt.loss$Xip&
                                       x.bool.dt.loss$Xiq)
                             ]]
    
    meta.sub.wt<-metadata[metadata$cohort%in%c(tissue)&
                             metadata$sample_id%in%
                             x.bool.dt.loss$sample_id[
                               which(!x.bool.dt.loss$Xip|
                                       !x.bool.dt.loss$Xiq)
                             ]]
    
    achill.mut<-achill[achill$ModelID%in%meta.sub.mut$participant,]
    achill.wt<- achill[achill$ModelID%in%meta.sub.wt$participant,]
  }else{
    meta.sub.mut<-metadata[metadata$cohort%in%c(tissue)&
                             metadata$sample_id%in%
                             x.bool.dt.loss$sample_id[
                               which(x.bool.dt.loss$Xip|
                                       x.bool.dt.loss$Xiq)
                             ]]
    
    achill.mut<-achill[achill$ModelID%in%meta.sub.mut$participant,]
    achill.wt<- achill[achill$ModelID%in%meta.sub$participant&
                         !achill$ModelID%in%meta.sub.mut$participant,]
  }
  if(nrow(achill.mut)>=3&nrow(achill.wt)>=3){
    for(gene in colnames(achill)[2:ncol(achill)]){
      sub.mut<-achill.mut[!is.na(achill.mut[[gene]]),]
      sub.wt<-achill.wt[!is.na(achill.wt[[gene]]),]
      
      n.essential<-length(which(achill.mut[,gene,with=FALSE]<(-0.5)))
      
      if(nrow(sub.mut)>=3&nrow(sub.wt)>=3){
        p.value<-tryCatch(t.test(as.numeric(unlist(achill.mut[,gene,with=FALSE])),
                                 as.numeric(unlist(achill.wt[,gene,with=FALSE])),
                                 var.equal=FALSE,na.action=na.omit)$p.value,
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
    write.table(stat.df,paste0("CCLE_dat/sig_dependencies/CRISPR/X_phased/",tissue.name,
                               "_Xi_del_sig_cohort_retest.txt"),sep='\t',quote=F,row.names=F)
  }
}

## perform pathway enrichemnts for significant dependencies in Bowel,Lung,Lymphoid,Esoph/Stomach (gprofiler)
library(gprofiler2)

celltypes<-c("OV")

# for(ct in celltypes){
#   
#   sig.dep<-fread(paste0("CCLE_dat/sig_dependencies/CRISPR/X_phased/",ct,
#                         "_Xi_del_sig_cohort.txt"))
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
#                     paste0("CCLE_dat/sig_dependencies/CRISPR/X_phased/pathway_enrichments/",
#                            ct,"_Xi_del_enriched_pathways_strict_cohort.txt"),
#                     sep='\t',quote=F,row.names=F)
#       }
#     }
#   }
# }

## plot violin plots of significant dependencies for chromothripsis cells
sub.dep<-data.table()
plot.dep<-data.table()

for(ct in celltypes){
  sig.dep<-fread(paste0("CCLE_dat/sig_dependencies/CRISPR/X_phased/",
                        ct,"_Xi_del_sig_cohort_retest.txt"))
  
  sig.ess<-sig.dep[sig.dep$qval<0.1&
                     (sig.dep$mut_avg-sig.dep$wt_avg)<0&
                     sig.dep$mut_avg<(-0.5)
                     #sig.dep$percent_essential>0.5
                   ,]
  
  sub.dep<-rbind(sub.dep,sig.ess)
  
  meta.sub<-metadata[metadata$cohort%in%c(ct)]
  
  meta.sub.mut<-metadata[metadata$cohort%in%c(ct)&
                           metadata$sample_id%in%x.bool.dt.loss$sample_id[
                             which(x.bool.dt.loss$Xip&
                                     x.bool.dt.loss$Xiq)
                           ]]
  meta.sub.wt<-metadata[metadata$cohort%in%c(ct)&
                           metadata$sample_id%in%x.bool.dt.loss$sample_id[
                             which(!x.bool.dt.loss$Xip|
                                     !x.bool.dt.loss$Xiq)
                           ]]
  
  for(subgene in sig.ess$geneID){
    achill.plot<-data.table(Gene=subgene,
                            value=unlist(achill[
                              achill$ModelID%in%meta.sub$participant,
                              colnames(achill)%in%
                                c(subgene),with=FALSE]),
                            tissue=ct,
                            chromothripsis="No Xi loss",
                            ModelID=unlist(achill$ModelID[
                              achill$ModelID%in%meta.sub$participant])
    )
    achill.plot$chromothripsis[achill.plot$ModelID%in%
                                 meta.sub.mut$participant]<-"Xi loss"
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

colnames(plot.dep)[colnames(plot.dep)%in%c("chromothripsis")]<-"Xi status"

## violin plots of significant dependencies by tissue
ggplot(plot.dep, aes(y=value, x=Gene,fill=`Xi status`)) + 
  geom_boxplot(position=position_dodge(width=0.8))+
  geom_point(size=1,alpha=0.8,shape=1,
             position=position_dodge(width=0.8),
             aes(group=`Xi status`))+
  theme_classic()+
  #facet_wrap(~tissue,scale="free_y")+
  scale_color_manual(values=c("No Xi loss"="black",
                              "Xi loss"="black"))+
  scale_fill_manual(values=c("No Xi loss"="#1f77b4",
                             "Xi loss"="#ff7f0e"))+
  theme(axis.text=element_text(size=6,color="black"),
        axis.title=element_text(size=6),
        legend.text=element_text(size=6),
        legend.title=element_text(size=6),
        strip.text=element_text(size=6),
        strip.background = element_blank())+
  # geom_text_repel(data=test.df[test.df$qval_tau<0.1],aes(label=`Fly Symbol`),
  #                 size=5,max.overlaps = 10)+
  #guides(fill = guide_legend(override.aes = aes(text = "")))+
  geom_hline(aes(yintercept=(-0.5)), colour="black", linetype="dashed")+
  ylab('Dependency score')+
  xlab('Gene')
  #coord_flip()
ggsave("CCLE_dat/plots/suppfigs/sig_dep_by_cohort_Xi_del_retest_OV.pdf",width=2.541667,height=1.656250)
ggsave("CCLE_dat/plots/suppfigs/sig_dep_by_cohort_Xi_del_retest_OV.png",width=2.541667,height=1.656250)


## plot pathway enrichment

## check if just Xiq loss
for(tissue in unique(metadata$oncotree_lineage[metadata$sample_id%in%
                                               x.bool.dt.loss$sample_id[
                                                 which(x.bool.dt.loss$Xiq)
                                               ]])){
  print(tissue)
  stat.df<-data.table()
  meta.sub<-metadata[metadata$oncotree_lineage%in%c(tissue)]
  
  meta.sub.mut<-metadata[metadata$oncotree_lineage%in%c(tissue)&
                           metadata$sample_id%in%
                           x.bool.dt.loss$sample_id[
                             which(
                               x.bool.dt.loss$Xiq)
                           ]]
  
  achill.mut<-achill[achill$ModelID%in%meta.sub.mut$participant,]
  achill.wt<- achill[achill$ModelID%in%meta.sub$participant&
                       !achill$ModelID%in%meta.sub.mut$participant,]
  for(gene in colnames(achill)[2:ncol(achill)]){
    if(nrow(achill.mut)>=3&nrow(achill.wt)>=3){
      
        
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
      
    }else{
      
      temp.stat<-data.table(lineage=tissue,geneID=gene,
                            p_val=1,fold_change=0,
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
  write.table(stat.df,paste0("CCLE_dat/sig_dependencies/CRISPR/X_phased/",tissue.name,
                             "_Xiq_loss_sig_cohort_retest.txt"),sep='\t',quote=F,row.names=F)
}

## perform pathway enrichemnts for significant dependencies in Bowel,Lung,Lymphoid,Esoph/Stomach (gprofiler)
library(gprofiler2)

celltypes<-c("OV")

# for(ct in celltypes){
#   
#   sig.dep<-fread(paste0("CCLE_dat/sig_dependencies/CRISPR/X_phased/",ct,
#                         "_Xiq_loss_sig_cohort_retest.txt"))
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
#                     paste0("CCLE_dat/sig_dependencies/CRISPR/X_phased/pathway_enrichments/",
#                            ct,"_Xiq_loss_enriched_pathways_strict_cohort_retest.txt"),
#                     sep='\t',quote=F,row.names=F)
#       }
#     }
#   }
# }

## plot violin plots of significant dependencies for chromothripsis cells
sub.dep<-data.table()
plot.dep<-data.table()

for(ct in celltypes){
  sig.dep<-fread(paste0("CCLE_dat/sig_dependencies/CRISPR/X_phased/",
                        ct,"_Xiq_loss_sig_cohort_retest.txt"))
  
  sig.ess<-sig.dep[sig.dep$qval<0.1&
                     sig.dep$percent_essential>0.5,]
  
  sub.dep<-rbind(sub.dep,sig.ess)
  
  meta.sub<-metadata[metadata$oncotree_lineage%in%c(ct,"Esophagus/Stomach","CNS/Brain")]
  
  meta.sub.mut<-metadata[metadata$oncotree_lineage%in%c(ct,"Esophagus/Stomach","CNS/Brain")&
                           metadata$sample_id%in%x.bool.dt.loss$sample_id[
                             which(x.bool.dt.gain$Xiq)
                           ]]
  
  for(subgene in sig.ess$geneID){
    achill.plot<-data.table(Gene=subgene,
                            value=unlist(achill[
                              achill$ModelID%in%meta.sub$participant,
                              colnames(achill)%in%
                                sig.ess$geneID,with=FALSE]),
                            tissue=ct,
                            chromothripsis="No Xiq loss",
                            ModelID=unlist(achill$ModelID[
                              achill$ModelID%in%meta.sub$participant])
    )
    achill.plot$chromothripsis[achill.plot$ModelID%in%
                                 meta.sub.mut$participant]<-"Xiq loss"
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

colnames(plot.dep)[colnames(plot.dep)%in%c("chromothripsis")]<-"Xiq status"

## violin plots of significant dependencies by tissue
ggplot(plot.dep, aes(y=value, x=Gene,fill=`Xiq status`)) + 
  geom_split_violin()+
  geom_point(data=plot.dep[plot.dep$`Xiq status`%in%
                             c("Xiq loss")],
             size=1,alpha=0.8)+
  theme_classic()+
  facet_wrap(~tissue,scale="free_y")+
  scale_color_manual(values=c("No Xiq loss"="black",
                              "Xiq loss"="black"))+
  scale_fill_manual(values=c("No Xiq loss"="#1f77b4",
                             "Xiq loss"="#ff7f0e"))+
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
ggsave("CCLE_dat/plots/sig_dep_by_cohort_Xiq_loss_retest.pdf",width=5.01,height=5.57)
ggsave("CCLE_dat/plots/sig_dep_by_cohort_Xiq_loss_retest.png",width=5.01,height=5.57)


