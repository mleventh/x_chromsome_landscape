library(data.table)
library(glue)
library(ggplot2)
library(ggpubr)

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

## try again, but calculate just Xa and Xi per chromosome mutation rates
## size of chrX in hg38
chr.sizes<-fread("/czdata/References/GRCh38/ChrArms.txt")

auto.lens<-chr.sizes[grepl("q",chr.sizes$label)&
                       !grepl("X|Y",chr.sizes$label),]

autosome.size<-sum(auto.lens$right)/1e6
genome.size<-156040895/1e6
full.genome<-3099734149/1e6

## replace with arm-level measure
assignment.table<-fread("/czlab/mleventh/TCGA_phase/X_chrom_deseq/X_count_table_all_cohort_matrix_OV_review_purity_mets.txt")
# 
# gencode.exon<-fread("/czdata/mleventh/ref/exon_bounds.tsv.gz")

cohort.list<-c("ACC","BLCA","LGG","BRCA",
               "CESC","CHOL","CRC","ESCA","GBM",
               "HNSC","KICH","KIRC","KIRP","LIHC","LUAD","LUSC","DLBC","MESO",
               "OV","PAAD","PCPG","SARC","SKCM","PRAD","TGCT",
               "STAD",
               "THYM","THCA","UCS","UCEC",
               "UVM")

## first collect all the autosomal monosomies, disomies and X mut burdens
disomy.burden<-data.table()
monosomy.burden<-data.table()
x.burden<-data.table()

filtered.files<-fread("/czdata/mleventh/CGC_ref/TCGA_WGS_sample_decisions.tsv")
filtered.files.keep<-filtered.files[filtered.files$`Decision 1`%in%c("keep")]

december.filt<-fread("/czdata/mleventh/CGC_ref/TCGA_december_filter_tumors.txt")

filtered.files.keep<-filtered.files.keep[!filtered.files.keep$tumor_sample_id%in%december.filt$participant_id,]

for(cohort in cohort.list){
  tmp.disomy<-fread(paste0("/czlab/mleventh/TCGA_phase/snv_associations/burdens/recover/composite/final_freeze/",
                           cohort,"_disomy_mutation_burden_nonoverlap.txt"))
  tmp.x<-fread(paste0("/czlab/mleventh/TCGA_phase/snv_associations/burdens/recover/composite/final_freeze/",
                      cohort,"_x_mutation_burden_nonoverlap.txt"))
  tmp.monosomy<-fread(paste0("/czlab/mleventh/TCGA_phase/snv_associations/burdens/recover/composite/final_freeze/",
                             cohort,"_monosomy_mutation_burden_nonoverlap.txt"))
  
  disomy.burden<-rbind(tmp.disomy[tmp.disomy$Tumor_Sample_Barcode%in%
                                    filtered.files.keep$tumor_sample_id],disomy.burden)
  monosomy.burden<-rbind(tmp.monosomy[tmp.monosomy$Tumor_Sample_Barcode%in%
                                        filtered.files.keep$tumor_sample_id],monosomy.burden)
  
  tmp.x$V1<-tmp.x$V1/1e6
  x.burden<-rbind(tmp.x[tmp.x$Tumor_Sample_Barcode%in%
                          filtered.files.keep$tumor_sample_id],x.burden)
}

x.mut.burden<-rbind(x.burden,monosomy.burden,disomy.burden)
#mut.burden8<-fread("/czlab/mleventh/TCGA_phase/snv_associations/8_chrom_mutation_burden_genome.txt")

arm.dist<-data.table()
for(cohort in cohort.list){
  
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

dat.mat.X<-tidyr::pivot_wider(arm.dist.nocent[
  arm.dist.nocent$haplotype%in%c("A")&
    grepl("X",arm.dist.nocent$chr_arm)],
  names_from = chr_arm, values_from = haplotype_mean)

dat.mat.X[dat.mat.X<0]<-0

participants<-dir("TCGA_terra_metadata/",pattern="participant.tsv")
participant.tables<-data.table()

for(i in 1:length(participants)){
  tmp.part<-fread(paste0("TCGA_terra_metadata/",participants[i]))
  participant.tables<-rbind(tmp.part,participant.tables,
                            fill=TRUE)
}

x.mut.xi.status<-merge(x.mut.burden,
                       dat.mat.X[,c("sample_id","Xip","Xiq","Xap",
                                    "Xaq")],
                       by.x=c("Tumor_Sample_Barcode"),
                       by.y=c("sample_id"))
x.mut.xi.status$sex<-"male"
x.mut.xi.status$sex[gsub("-[0-9A-Z]+$","",
                         x.mut.xi.status$Tumor_Sample_Barcode)%in%
                      participant.tables$submitter_id[
                        participant.tables$gender%in%c("female")]]<-"female"

xa.mut.rate<-x.mut.xi.status[x.mut.xi.status$Tumor_Sample_Barcode%in%
                               x.mut.xi.status$Tumor_Sample_Barcode[(x.mut.xi.status$sex%in%c("male")&
                                                                       round(x.mut.xi.status$Xap)==1&
                                                                       round(x.mut.xi.status$Xaq)==1)|
                                                                      (x.mut.xi.status$sex%in%c("female")&
                                                                         round(x.mut.xi.status$Xip)==0&
                                                                         round(x.mut.xi.status$Xiq)==0&
                                                                         round(x.mut.xi.status$Xap)==1&
                                                                         round(x.mut.xi.status$Xaq)==1)]]

xa.mut.plot<-x.mut.xi.status[x.mut.xi.status$Tumor_Sample_Barcode%in%
                               x.mut.xi.status$Tumor_Sample_Barcode[(x.mut.xi.status$sex%in%c("female")&
                                                                       round(x.mut.xi.status$Xap)==1&
                                                                       round(x.mut.xi.status$Xaq)==1&
                                                                       round(x.mut.xi.status$Xip)==1&
                                                                       round(x.mut.xi.status$Xiq)==1)]]
xa.mut.plot$label<-xa.mut.plot$group
xa.mut.plot$label[xa.mut.plot$group%in%c("autosomal disomy")]<-"autosome"
ggplot(xa.mut.plot[xa.mut.plot$group%in%
                     c("X","autosomal disomy")
], aes(
  y=V1,
  x=label
)) +
  # geom_violin(draw_quantiles = c(0.25, 0.5, 0.75),
  #    adjust=15,
  #   drop=FALSE
  # )+
  geom_boxplot(outlier.shape=NA,outliers=FALSE)+
  #geom_point(position=position_jitter(width=0.025))+
  theme_classic()+
  facet_wrap(~cohort,scales="free_y")+
  theme(axis.text.x=element_text(size=6,color="black",
                                 angle=0),
        axis.text.y=element_text(size=6,color="black"),
        axis.title=element_text(size=6,color="black"),
        legend.text=element_text(size=6),
        legend.title=element_text(size=6),
        strip.text=element_text(size=6),
        strip.background = element_blank())+
  #scale_y_continuous(trans="log10")+
  ylab('mutations per megabase')+
  xlab('Cohort')
ggsave("/czlab/mleventh/TCGA_phase/snv_associations/plots/Xa_mutation_burden_by_cohort_vs_auto_del_nodup_sex_bycohort.pdf",
       width=dev.size()[1],height=dev.size()[2])
ggsave("/czlab/mleventh/TCGA_phase/snv_associations/plots/Xa_mutation_burden_by_cohort_vs_auto_del_nodup_sex_bycohort.png",
       width=dev.size()[1],height=dev.size()[2])

ggplot(xa.mut.plot[xa.mut.plot$group%in%
                     c("X","autosomal disomy")
], aes(
  y=V1,
  x=label
)) +
  # geom_violin(#draw_quantiles = c(0.25, 0.5, 0.75),
  #             #adjust=15,
  #             #drop=FALSE
  # )+
  geom_boxplot(outlier.shape=NA,width=0.5,outliers=FALSE)+
  #geom_point(position=position_jitter(width=0.025))+
  theme_classic()+
  theme(axis.text.x=element_text(size=6,color="black",
                                 angle=0),
        axis.text.y=element_text(size=6,color="black"),
        axis.title=element_text(size=6,color="black"),
        legend.text=element_text(size=6),
        legend.title=element_text(size=6),
        strip.text=element_text(size=6),
        strip.background = element_blank())+
  #scale_y_continuous(trans="log10")+
  ylab('mutations per megabase')+
  xlab('Cohort')
ggsave("/czlab/mleventh/TCGA_phase/snv_associations/plots/november_freeze/X_mutation_burden_by_cohort_vs_auto_del_nodup_sex_combined.pdf",
       width=3.4204,height=1.8888)
ggsave("/czlab/mleventh/TCGA_phase/snv_associations/plots/november_freeze/X_mutation_burden_by_cohort_vs_auto_del_nodup_sex_combined.png",
       width=3.4204,height=1.8888)

intersec.samp<-intersect(xa.mut.plot$Tumor_Sample_Barcode[xa.mut.plot$group%in%
                                                            c("X")],
                         xa.mut.plot$Tumor_Sample_Barcode[xa.mut.plot$group%in%
                                                            c("autosomal disomy")])
p.val<-wilcox.test(xa.mut.plot$V1[xa.mut.plot$group%in%
                                    c("X")&
                                    xa.mut.plot$Tumor_Sample_Barcode%in%intersec.samp],
                   xa.mut.plot$V1[xa.mut.plot$group%in%
                                    c("autosomal disomy")&
                                    xa.mut.plot$Tumor_Sample_Barcode%in%intersec.samp],
                   paired=TRUE)$p.value

stat.dt<-data.table()
for(chrt in unique(xa.mut.plot$cohort)){
  tmp.dt<-xa.mut.plot[xa.mut.plot$Tumor_Sample_Barcode%in%intersec.samp&
                        xa.mut.plot$cohort%in%c(chrt)]
  
  if(nrow(tmp.dt)>0){
    p.val<-wilcox.test(xa.mut.plot$V1[xa.mut.plot$group%in%
                                        c("X")&
                                        xa.mut.plot$Tumor_Sample_Barcode%in%intersec.samp&
                                        xa.mut.plot$cohort%in%c(chrt)],
                       xa.mut.plot$V1[xa.mut.plot$group%in%
                                        c("autosomal disomy")&
                                        xa.mut.plot$Tumor_Sample_Barcode%in%intersec.samp&
                                        xa.mut.plot$cohort%in%c(chrt)],
                       paired=TRUE)$p.value
    
    tmp.stat<-data.table(cohort=chrt,p_value=p.val,comparison=c("X vs autosome"))
    stat.dt<-rbind(stat.dt,tmp.stat)
  }
}

stat.dt$padj<-p.adjust(stat.dt$p_value,method="fdr")

x.auto.merge<-merge(xa.mut.plot[xa.mut.plot$group%in%c("autosomal disomy")],
                    xa.mut.plot[xa.mut.plot$group%in%c("X"),],
                    by=c("Tumor_Sample_Barcode"))
reg.overall<-lm(x.auto.merge$V1.y~x.auto.merge$V1.x)
reg.res<-summary(reg.overall)

reg.res.out<-data.table(r2=reg.res$adj.r.squared,
                        coef=reg.res$coefficients[2,1],
                        intercept=reg.res$coefficients[1,1])

regression.res<-data.table()
for(chrt in unique(x.auto.merge$cohort.x)){
  x.tmp<-x.auto.merge[x.auto.merge$cohort.x%in%c(chrt)]
  linear.fit<-lm(x.tmp$V1.y ~ x.tmp$V1.x)
  sum.res<-summary(linear.fit)
  
  tmp.res<-data.table(r2=sum.res$adj.r.squared,
                      coef=sum.res$coefficients[2,1],
                      intercept=sum.res$coefficients[1,1],
                      cohort=chrt)
  regression.res<-rbind(regression.res,tmp.res)
}

write.table(regression.res,"/czlab/mleventh/TCGA_phase/snv_associations/X_auto_pred_update.txt",
            sep='\t',quote=F,row.names=F)

write.table(reg.res.out,"/czlab/mleventh/TCGA_phase/snv_associations/X_auto_pred_overall_update.txt",
            sep='\t',quote=F,row.names=F)

ggplot(x.auto.merge,aes(x=V1.x,y=V1.y))+geom_point()+
  geom_smooth(method="lm")+#facet_wrap(~cohort.x,scales="free")+
  theme_classic()+
  theme(axis.text.x=element_text(size=6,color="black"),
        axis.text.y=element_text(size=6,color="black"),
        axis.title=element_text(size=6,color="black"),
        legend.text=element_text(size=6),
        legend.title=element_text(size=6),
        strip.text=element_text(size=6),
        strip.background = element_blank())+
  ylab('Xa mutation rate')+
  xlab('Autosomal mutation rate')+
  ggpubr::stat_cor(aes(label = after_stat(rr.label)),
                   label.x.npc = 0.01, label.y.npc = 0.99)
ggsave("/czlab/mleventh/TCGA_phase/snv_associations/plots/regression_all_cohort_nonoverlap.pdf",
       width=3.718750,height=2.020833)
ggsave("/czlab/mleventh/TCGA_phase/snv_associations/plots/regression_all_cohort_nonoverlap.png",
       width=3.718750,height=2.020833)

xa.mut.plot<-x.mut.xi.status[x.mut.xi.status$Tumor_Sample_Barcode%in%
                               x.mut.xi.status$Tumor_Sample_Barcode[
                                 x.mut.xi.status$sex%in%c("male")|
                                   (x.mut.xi.status$sex%in%c("female")&
                                      round(x.mut.xi.status$Xip)==0&
                                      round(x.mut.xi.status$Xiq)==0&
                                      round(x.mut.xi.status$Xap)==1&
                                      round(x.mut.xi.status$Xaq)==1)]]

xa.mut.plot.male<-x.mut.xi.status[x.mut.xi.status$Tumor_Sample_Barcode%in%
                                    x.mut.xi.status$Tumor_Sample_Barcode[
                                      x.mut.xi.status$sex%in%c("male")]&
                                    round(x.mut.xi.status$Xap)==1&
                                    round(x.mut.xi.status$Xaq)==1
]
xa.mut.plot.female<-x.mut.xi.status[x.mut.xi.status$Tumor_Sample_Barcode%in%
                                      x.mut.xi.status$Tumor_Sample_Barcode[
                                        (x.mut.xi.status$sex%in%c("female")&
                                           round(x.mut.xi.status$Xip)==0&
                                           round(x.mut.xi.status$Xiq)==0&
                                           round(x.mut.xi.status$Xap)==1&
                                           round(x.mut.xi.status$Xaq)==1)]]

x.auto.merge<-merge(xa.mut.plot[xa.mut.plot$group%in%c("autosomal disomy")&
                                  xa.mut.plot$V1<25,],
                    xa.mut.plot[xa.mut.plot$group%in%c("X")&
                                  xa.mut.plot$V1<25,],
                    by=c("Tumor_Sample_Barcode"))

reg.overall<-lm(x.auto.merge$V1.y~x.auto.merge$V1.x)
reg.res<-summary(reg.overall)

reg.res.out<-data.table(r2=reg.res$adj.r.squared,
                        coef=reg.res$coefficients[2,1],
                        intercept=reg.res$coefficients[1,1])

regression.res<-data.table()
for(chrt in unique(x.auto.merge$cohort.x)){
  x.tmp<-x.auto.merge[x.auto.merge$cohort.x%in%c(chrt)]
  linear.fit<-lm(x.tmp$V1.y ~ x.tmp$V1.x)
  sum.res<-summary(linear.fit)
  
  tmp.res<-data.table(r2=sum.res$adj.r.squared,
                      coef=sum.res$coefficients[2,1],
                      intercept=sum.res$coefficients[1,1],
                      cohort=chrt)
  regression.res<-rbind(regression.res,tmp.res)
}

## predict Xi mutation rate in females
xi.mut.rate<-x.mut.xi.status[(x.mut.xi.status$sex%in%c("female")&
                                (round(x.mut.xi.status$Xip)==1&round(x.mut.xi.status$Xiq)==1&
                                   (round(x.mut.xi.status$Xap)==1&round(x.mut.xi.status$Xaq)==1)))&
                               #round(x.mut.xi.status$abs2_ploidy_WGS)==2&
                               #x.mut.xi.status$V1<100&
                               x.mut.xi.status$V1<25&
                               x.mut.xi.status$Tumor_Sample_Barcode%in%
                               x.mut.xi.status$Tumor_Sample_Barcode[
                                 x.mut.xi.status$group%in%c("autosomal disomy")
                               ]
]

## limit to disomies
xi.auto.merge<-merge(xi.mut.rate[xi.mut.rate$group%in%c("autosomal disomy")],
                     xi.mut.rate[xi.mut.rate$group%in%c("X"),],
                     by=c("Tumor_Sample_Barcode"))

regi.overall<-lm(xi.auto.merge$V1.y~xi.auto.merge$V1.x)
regi.res<-summary(regi.overall)

x.auto.merge$x_status<-c("Xi loss or male")
xi.auto.merge$x_status<-c("Intact Xi female")

total.x.auto<-rbind(x.auto.merge,xi.auto.merge)

ggplot(total.x.auto,aes(x=V1.x,y=V1.y,
                        color=x_status))+geom_point(alpha=0.5)+
  geom_smooth(method="lm")+
  theme_classic()+
  theme(axis.text.x=element_text(size=6,color="black"),
        axis.text.y=element_text(size=6,color="black"),
        axis.title=element_text(size=6,color="black"),
        legend.text=element_text(size=6),
        legend.title=element_text(size=6),
        strip.text=element_text(size=6),
        strip.background = element_blank())+
  scale_colour_manual("X status",
                      values = c("#1f77b4","#ff7f0e"))+
  ylab('X mutations per megabase')+
  xlab('Autosomal disomy mutations per megabase')+
  ggpubr::stat_cor(aes(label = after_stat(rr.label)),
                   label.x.npc = 0.01, label.y.npc = 0.99,
                   size=2)+
  ggpubr::stat_regline_equation(label.x.npc = 0.2,label.y.npc = 0.98,size=2
  )
ggsave("/czlab/mleventh/TCGA_phase/snv_associations/plots/recover/x_auto_regression_all_grouped_nonhyper_nonverlap_disomy_update.pdf",
       width=3.95,height=2.4375)
ggsave("/czlab/mleventh/TCGA_phase/snv_associations/plots/recover/x_auto_regression_all_grouped_nonhyper_nonverlap_disomy_update.png",
       width=3.95,height=2.4375)

## plot and show regression of all female X, intact Xi vs the Xa and non-intact Xi, split male and female
x.auto.merge.female<-merge(xa.mut.plot.female[xa.mut.plot.female$group%in%c("autosomal disomy")&
                                                #xa.mut.plot.female$V1<100
                                                xa.mut.plot.female$V1<25
                                              ,],
                           xa.mut.plot.female[xa.mut.plot.female$group%in%c("X")&
                                                xa.mut.plot.female$V1<25
                                              #xa.mut.plot.female$V1<100
                                              ,],
                           by=c("Tumor_Sample_Barcode"))

reg.overall.fem<-lm(x.auto.merge.female$V1.y~x.auto.merge.female$V1.x)
reg.res.fem<-summary(reg.overall.fem)

reg.res.out.fem<-data.table(r2=reg.res.fem$adj.r.squared,
                            coef=reg.res.fem$coefficients[2,1],
                            intercept=reg.res.fem$coefficients[1,1])

x.auto.merge.male<-merge(xa.mut.plot.male[xa.mut.plot.male$group%in%c("autosomal disomy")&
                                            xa.mut.plot.male$V1<25
                                          #xa.mut.plot.male$V1<100
                                          ,],
                         xa.mut.plot.male[xa.mut.plot.male$group%in%c("X")&
                                            xa.mut.plot.male$V1<25
                                          #xa.mut.plot.male$V1<100
                                          ,],
                         by=c("Tumor_Sample_Barcode"))

reg.overall.male<-lm(x.auto.merge.male$V1.y~x.auto.merge.male$V1.x)
reg.res.male<-summary(reg.overall.male)

reg.res.out.male<-data.table(r2=reg.res.male$adj.r.squared,
                             coef=reg.res.male$coefficients[2,1],
                             intercept=reg.res.male$coefficients[1,1])

x.auto.merge.male$x_status<-c("male")
x.auto.merge.female$x_status<-c("Xi loss female")

total.x.auto<-rbind(x.auto.merge.male,x.auto.merge.female,xi.auto.merge)

#1.6763, 1.8885, but plot visible at 3.322917W, scale up by 1.982293
ggplot(total.x.auto,aes(x=V1.x,y=V1.y,
                        color=x_status))+geom_point(alpha=0.5)+
  geom_smooth(method="lm")+
  theme_classic()+
  theme(axis.text.x=element_text(size=6,color="black"),
        axis.text.y=element_text(size=6,color="black"),
        axis.title=element_text(size=6,color="black"),
        legend.text=element_text(size=6),
        legend.title=element_text(size=6),
        strip.text=element_text(size=6),
        strip.background = element_blank())+
  
  ylab('X mutations per megabase')+
  xlab('Autosomal disomy mutations per megabase')+
  ggpubr::stat_cor(aes(label = after_stat(rr.label)),
                   label.x.npc = 0.01, label.y.npc = 0.99,
                   size=2)+
  ggpubr::stat_regline_equation(label.x.npc = 0.2,label.y.npc = 0.98,size=6/.pt
  )+
  geom_abline(aes(slope=0.5,intercept=0,color="expected\nmonosomy"),linetype="dashed")+
  geom_abline(aes(slope=1,intercept=0,color="expected\ndisomy"),linetype="dashed")+
  scale_colour_manual("X status",
                      values = c("black","grey","#1f77b4","#ff7f0e","#d62728"))+
  xlim(c(0,30))+
  ylim(c(0,30))
ggsave("/czlab/mleventh/TCGA_phase/snv_associations/plots/x_auto_regression_all_grouped_nonhyper_nonverlap_disomy_male_female_split_recover_update.pdf",
       width=3.95,height=3.95)
ggsave("/czlab/mleventh/TCGA_phase/snv_associations/plots/x_auto_regression_all_grouped_nonhyper_nonverlap_disomy_male_female_split_recover_update.png",
       width=3.95,height=3.95)

## split each group
ggplot(total.x.auto[total.x.auto$x_status%in%c("male")],
       aes(x=V1.x,y=V1.y,color=x_status))+geom_point(alpha=0.5)+
  geom_smooth(method="lm")+
  theme_classic()+
  theme(axis.text.x=element_text(size=6,color="black"),
        axis.text.y=element_text(size=6,color="black"),
        axis.title=element_text(size=6,color="black"),
        legend.text=element_text(size=6),
        legend.title=element_text(size=6),
        strip.text=element_text(size=6),
        strip.background = element_blank())+
  
  ylab('X mutations per megabase')+
  xlab('Autosomal disomy mutations per megabase')+
  # ggpubr::stat_cor(aes(label = after_stat(rr.label)),
  #                  label.x.npc = 0.01, label.y.npc = 0.99,
  #                  size=2)+
  ggpubr::stat_regline_equation(#label.x.npc = 0.2,
    label.y.npc = 0.98,size=6/.pt
  )+
  geom_abline(aes(slope=0.5,intercept=0,color="expected\nmonosomy"),linetype="dashed")+
  #geom_abline(aes(slope=1,intercept=0,color="expected\ndisomy"),linetype="dashed")+
  scale_colour_manual("X status",
                      values = c("black","#ff7f0e"))+
  xlim(c(0,25))+
  ylim(c(0,25))
ggsave("/czlab/mleventh/TCGA_phase/snv_associations/plots/november_freeze/nonhyper_maleonly_malefix.pdf",
       width=2.354167,height=1.218750)
ggsave("/czlab/mleventh/TCGA_phase/snv_associations/plots/november_freeze/nonhyper_maleonly_malefix.png",
       width=2.354167,height=1.218750)

ggplot(total.x.auto[total.x.auto$x_status%in%c("Xi loss female")],
       aes(x=V1.x,y=V1.y,color=x_status))+geom_point(alpha=0.5)+
  geom_smooth(method="lm")+
  theme_classic()+
  theme(axis.text.x=element_text(size=6,color="black"),
        axis.text.y=element_text(size=6,color="black"),
        axis.title=element_text(size=6,color="black"),
        legend.text=element_text(size=6),
        legend.title=element_text(size=6),
        strip.text=element_text(size=6),
        strip.background = element_blank())+
  
  ylab('X mutations per megabase')+
  xlab('Autosomal disomy mutations per megabase')+
  # ggpubr::stat_cor(aes(label = after_stat(rr.label)),
  #                  label.x.npc = 0.01, label.y.npc = 0.99,
  #                  size=2)+
  ggpubr::stat_regline_equation(#label.x.npc = 0.2,
    label.y.npc = 0.98,size=6/.pt
  )+
  geom_abline(aes(slope=0.5,intercept=0,color="expected\nmonosomy"),linetype="dashed")+
  #geom_abline(aes(slope=1,intercept=0,color="expected\ndisomy"),linetype="dashed")+
  scale_colour_manual("X status",
                      values = c("black","#d62728"))+
  xlim(c(0,25))+
  ylim(c(0,25))
ggsave("/czlab/mleventh/TCGA_phase/snv_associations/plots/november_freeze/nonhyper_femaleonly_loss.pdf",
       width=2.354167,height=1.218750)
ggsave("/czlab/mleventh/TCGA_phase/snv_associations/plots/november_freeze/nonhyper_femaleonly_loss.png",
       width=2.354167,height=1.218750)

ggplot(total.x.auto[total.x.auto$x_status%in%c("Intact Xi female")],
       aes(x=V1.x,y=V1.y,color=x_status))+geom_point(alpha=0.5)+
  geom_smooth(method="lm")+
  theme_classic()+
  theme(axis.text.x=element_text(size=6,color="black"),
        axis.text.y=element_text(size=6,color="black"),
        axis.title=element_text(size=6,color="black"),
        legend.text=element_text(size=6),
        legend.title=element_text(size=6),
        strip.text=element_text(size=6),
        strip.background = element_blank())+
  
  ylab('X mutations per megabase')+
  xlab('Autosomal disomy mutations per megabase')+
  # ggpubr::stat_cor(aes(label = after_stat(rr.label)),
  #                  label.x.npc = 0.01, label.y.npc = 0.99,
  #                  size=2)+
  ggpubr::stat_regline_equation(#label.x.npc = 0.2,
    label.y.npc = 0.98,size=6/.pt
  )+
  geom_abline(aes(slope=1,intercept=0,color="expected\ndisomy"),linetype="dashed")+
  scale_colour_manual("X status",
                      values = c("black","#1f77b4"))+
  xlim(c(0,25))+
  ylim(c(0,25))
ggsave("/czlab/mleventh/TCGA_phase/snv_associations/plots/november_freeze/nonhyper_femaleonly_xintact.pdf",
       width=2.354167,height=1.218750)
ggsave("/czlab/mleventh/TCGA_phase/snv_associations/plots/november_freeze/nonhyper_femaleonly_xintact.png",
       width=2.354167,height=1.218750)

## repeat but with the hypermuts
xi.mut.rate<-x.mut.xi.status[(x.mut.xi.status$sex%in%c("female")&
                                (round(x.mut.xi.status$Xip)==1&round(x.mut.xi.status$Xiq)==1&
                                   round(x.mut.xi.status$Xap)==1&round(x.mut.xi.status$Xaq)==1))&
                               #round(x.mut.xi.status$abs2_ploidy_WGS)==2&
                               x.mut.xi.status$Tumor_Sample_Barcode%in%
                               x.mut.xi.status$Tumor_Sample_Barcode[
                                 x.mut.xi.status$group%in%c("autosomal disomy")
                               ]]

## limit to disomies
xi.auto.merge<-merge(xi.mut.rate[xi.mut.rate$group%in%c("autosomal disomy")],
                     xi.mut.rate[xi.mut.rate$group%in%c("X"),],
                     by=c("Tumor_Sample_Barcode"))

x.auto.merge.female<-merge(xa.mut.plot.female[xa.mut.plot.female$group%in%c("autosomal disomy"),],
                           xa.mut.plot.female[xa.mut.plot.female$group%in%c("X"),],
                           by=c("Tumor_Sample_Barcode"))

reg.overall.fem<-lm(x.auto.merge.female$V1.y~x.auto.merge.female$V1.x)
reg.res.fem<-summary(reg.overall.fem)

reg.res.out.fem<-data.table(r2=reg.res.fem$adj.r.squared,
                            coef=reg.res.fem$coefficients[2,1],
                            intercept=reg.res.fem$coefficients[1,1])

x.auto.merge.male<-merge(xa.mut.plot.male[xa.mut.plot.male$group%in%c("autosomal disomy"),],
                         xa.mut.plot.male[xa.mut.plot.male$group%in%c("X"),],
                         by=c("Tumor_Sample_Barcode"))

reg.overall.male<-lm(x.auto.merge.male$V1.y~x.auto.merge.male$V1.x)
reg.res.male<-summary(reg.overall.male)

reg.res.out.male<-data.table(r2=reg.res.male$adj.r.squared,
                             coef=reg.res.male$coefficients[2,1],
                             intercept=reg.res.male$coefficients[1,1])

xi.auto.merge$x_status<-c("female")
x.auto.merge.male$x_status<-c("male")
x.auto.merge.female$x_status<-c("Xi loss female")

total.x.auto<-rbind(x.auto.merge.male,x.auto.merge.female,xi.auto.merge)

ggplot(total.x.auto,aes(x=V1.x,y=V1.y,
                        color=x_status))+geom_point(alpha=0.5)+
  geom_smooth(method="lm")+
  theme_classic()+
  theme(axis.text.x=element_text(size=6,color="black"),
        axis.text.y=element_text(size=6,color="black"),
        axis.title=element_text(size=6,color="black"),
        legend.text=element_text(size=6),
        legend.title=element_text(size=6),
        strip.text=element_text(size=6),
        strip.background = element_blank())+
  ylab('X mutations per megabase')+
  xlab('Autosomal disomy mutations per megabase')+
  ggpubr::stat_cor(aes(label = after_stat(rr.label)),
                   label.x.npc = 0.01, label.y.npc = 0.99,
                   size=2)+
  ggpubr::stat_regline_equation(label.x.npc = 0.2,label.y.npc = 0.98,size=2
  )+
  geom_abline(aes(slope=0.5,intercept=0,color="expected monosomy"),linetype="dashed")+
  geom_abline(aes(slope=1,intercept=0,color="expected disomy"),linetype="dashed")+
  scale_colour_manual("X status",
                      values = c("black","grey","#1f77b4","#ff7f0e","#d62728"))+
  xlim(c(0,350))+
  ylim(c(0,500))
ggsave("/czlab/mleventh/TCGA_phase/snv_associations/plots/x_auto_regression_all_grouped_hyper_nonverlap_disomy_male_female_split_recover_update.pdf",
       width=3.95,height=3.95)
ggsave("/czlab/mleventh/TCGA_phase/snv_associations/plots/x_auto_regression_all_grouped_hyper_nonverlap_disomy_male_female_split_recover_update.png",
       width=3.95,height=3.95)

ggplot(total.x.auto[total.x.auto$x_status%in%c("male")],
       aes(x=V1.x,y=V1.y,color=x_status))+geom_point(alpha=0.5)+
  geom_smooth(method="lm")+
  theme_classic()+
  theme(axis.text.x=element_text(size=6,color="black"),
        axis.text.y=element_text(size=6,color="black"),
        axis.title=element_text(size=6,color="black"),
        legend.text=element_text(size=6),
        legend.title=element_text(size=6),
        strip.text=element_text(size=6),
        strip.background = element_blank())+
  
  ylab('X mutations per megabase')+
  xlab('Autosomal disomy mutations per megabase')+
  # ggpubr::stat_cor(aes(label = after_stat(rr.label)),
  #                  label.x.npc = 0.01, label.y.npc = 0.99,
  #                  size=2)+
  ggpubr::stat_regline_equation(#label.x.npc = 0.2,
    label.y.npc = 0.98,size=6/.pt
  )+
  geom_abline(aes(slope=0.5,intercept=0,color="expected\nmonosomy"),linetype="dashed")+
  #geom_abline(aes(slope=1,intercept=0,color="expected\ndisomy"),linetype="dashed")+
  scale_colour_manual("X status",
                      values = c("black","#ff7f0e"))+
  xlim(c(0,350))+
  ylim(c(0,350))
ggsave("/czlab/mleventh/TCGA_phase/snv_associations/plots/november_freeze/hyper_maleonly_malefix.pdf",
       width=2.354167,height=1.218750)
ggsave("/czlab/mleventh/TCGA_phase/snv_associations/plots/november_freeze/hyper_maleonly_malefix.png",
       width=2.354167,height=1.218750)

ggplot(total.x.auto[total.x.auto$x_status%in%c("Xi loss female")],
       aes(x=V1.x,y=V1.y,color=x_status))+geom_point(alpha=0.5)+
  geom_smooth(method="lm")+
  theme_classic()+
  theme(axis.text.x=element_text(size=6,color="black"),
        axis.text.y=element_text(size=6,color="black"),
        axis.title=element_text(size=6,color="black"),
        legend.text=element_text(size=6),
        legend.title=element_text(size=6),
        strip.text=element_text(size=6),
        strip.background = element_blank())+
  
  ylab('X mutations per megabase')+
  xlab('Autosomal disomy mutations per megabase')+
  # ggpubr::stat_cor(aes(label = after_stat(rr.label)),
  #                  label.x.npc = 0.01, label.y.npc = 0.99,
  #                  size=2)+
  ggpubr::stat_regline_equation(#label.x.npc = 0.2,
    label.y.npc = 0.98,size=6/.pt
  )+
  geom_abline(aes(slope=0.5,intercept=0,color="expected\nmonosomy"),linetype="dashed")+
  #geom_abline(aes(slope=1,intercept=0,color="expected\ndisomy"),linetype="dashed")+
  scale_colour_manual("X status",
                      values = c("black","#d62728"))+
  xlim(c(0,100))+
  ylim(c(0,100))
ggsave("/czlab/mleventh/TCGA_phase/snv_associations/plots/november_freeze/hyper_femaleonly_loss.pdf",
       width=2.354167,height=1.218750)
ggsave("/czlab/mleventh/TCGA_phase/snv_associations/plots/november_freeze/hyper_femaleonly_loss.png",
       width=2.354167,height=1.218750)

ggplot(total.x.auto[total.x.auto$x_status%in%c("female")],
       aes(x=V1.x,y=V1.y,color=x_status))+geom_point(alpha=0.5)+
  geom_smooth(method="lm")+
  theme_classic()+
  theme(axis.text.x=element_text(size=6,color="black"),
        axis.text.y=element_text(size=6,color="black"),
        axis.title=element_text(size=6,color="black"),
        legend.text=element_text(size=6),
        legend.title=element_text(size=6),
        strip.text=element_text(size=6),
        strip.background = element_blank())+
  
  ylab('X mutations per megabase')+
  xlab('Autosomal disomy mutations per megabase')+
  # ggpubr::stat_cor(aes(label = after_stat(rr.label)),
  #                  label.x.npc = 0.01, label.y.npc = 0.99,
  #                  size=2)+
  ggpubr::stat_regline_equation(#label.x.npc = 0.2,
    label.y.npc = 0.98,size=6/.pt
  )+
  geom_abline(aes(slope=1,intercept=0,color="expected\ndisomy"),linetype="dashed")+
  scale_colour_manual("X status",
                      values = c("black","#1f77b4"))+
  xlim(c(0,500))+
  ylim(c(0,500))
ggsave("/czlab/mleventh/TCGA_phase/snv_associations/plots/november_freeze/hyper_femaleonly_xintact.pdf",
       width=2.354167,height=1.218750)
ggsave("/czlab/mleventh/TCGA_phase/snv_associations/plots/november_freeze/hyper_femaleonly_xintact.png",
       width=2.354167,height=1.218750)

regi.overall<-lm(xi.auto.merge$V1.y~xi.auto.merge$V1.x)
regi.res<-summary(regi.overall)

xi.auto.merge$x_status<-c("Intact Xi female")

# xi.auto.merge$ploidy<-xi.auto.merge$abs2_ploidy_WGS
# x.mut.xi.status$ploidy<-x.mut.xi.status$abs2_ploidy_WGS
#xi.reg.merge<-merge(xi.mut.rate,reg.res.out,by=c("cohort"))
xi.reg.merge<-x.mut.xi.status[(x.mut.xi.status$sex%in%c("female")&
                                 (round(x.mut.xi.status$Xip)==1&
                                    round(x.mut.xi.status$Xiq)==1&
                                    round(x.mut.xi.status$Xap)==1&
                                    round(x.mut.xi.status$Xaq)==1))&
                                #round(x.mut.xi.status$ploidy)==2&
                                x.mut.xi.status$Tumor_Sample_Barcode%in%
                                x.mut.xi.status$Tumor_Sample_Barcode[
                                  x.mut.xi.status$group%in%c("autosomal disomy")
                                ]]
xi.reg.merge$coef<-reg.res.out$coef
xi.reg.merge$intercept<-reg.res.out$intercept

auto.muts<-xi.reg.merge[xi.reg.merge$group%in%c("autosomal disomy")&
                          xi.reg.merge$Tumor_Sample_Barcode%in%
                          xi.reg.merge$Tumor_Sample_Barcode[xi.reg.merge$group%in%c("X")],]
x.muts<-xi.reg.merge[xi.reg.merge$group%in%c("X")&xi.reg.merge$Tumor_Sample_Barcode%in%
                       auto.muts$Tumor_Sample_Barcode,]

xa.rate<-auto.muts$V1*auto.muts$coef+auto.muts$intercept
xi.rate<-x.muts$V1-xa.rate
xi.rate[xi.rate<0]<-0

xa.df<-x.muts
xa.df$group<-"Xa"
xa.df$V1<-xa.rate

xi.df<-x.muts
xi.df$group<-"Xi"
xi.df$V1<-xi.rate

xi.mut.rate.plot<-rbind(xi.reg.merge,xa.df,xi.df)

x.auto.stat<-data.table()
for(chrt in unique(xi.mut.rate.plot$cohort)){
  tmp.dat<-xi.mut.rate.plot[xi.mut.rate.plot$cohort%in%c(chrt)]
  
  tmp.dat<-tidyr::pivot_wider(tmp.dat[,c("group","Tumor_Sample_Barcode",
                                         "V1")],names_from=group,
                              values_from=V1,values_fn=median)
  
  # if(length(which(tmp.dat$sex%in%c("female")))>0&
  #    length(which(tmp.dat$sex%in%c("male")))>0){
  tmp.p<-wilcox.test(tmp.dat$X,
                     tmp.dat$`autosomal disomy`,
                     paired=TRUE)
  stat.dt<-data.table(cohort=chrt,pval=tmp.p$p.value,
                      change=median(tmp.dat$X-tmp.dat$`autosomal disomy`,na.rm=TRUE),
                      comparison="X vs auto")
  x.auto.stat<-rbind(x.auto.stat,stat.dt)
  
  tmp.p<-wilcox.test(tmp.dat$Xa,
                     tmp.dat$`autosomal monosomy`,
                     paired=TRUE)
  stat.dt<-data.table(cohort=chrt,pval=tmp.p$p.value,
                      change=median(tmp.dat$Xa-tmp.dat$`autosomal monosomy`,na.rm=TRUE),
                      comparison="Xa vs auto")
  x.auto.stat<-rbind(x.auto.stat,stat.dt)
  
  tmp.p<-wilcox.test(tmp.dat$Xi,
                     tmp.dat$`autosomal monosomy`,paired=TRUE)
  stat.dt<-data.table(cohort=chrt,pval=tmp.p$p.value,
                      change=median(tmp.dat$Xi-tmp.dat$`autosomal monosomy`,na.rm=TRUE),
                      comparison="Xi vs auto")
  x.auto.stat<-rbind(x.auto.stat,stat.dt)
  
  tmp.p<-wilcox.test(tmp.dat$Xa,
                     tmp.dat$Xi,
                     paired=TRUE)
  stat.dt<-data.table(cohort=chrt,pval=tmp.p$p.value,
                      change=median(tmp.dat$Xa-tmp.dat$Xi),
                      comparison="Xa vs Xi")
  x.auto.stat<-rbind(x.auto.stat,stat.dt)
  
  tmp.p<-wilcox.test(tmp.dat$X,
                     tmp.dat$`autosomal disomy`,
                     paired=TRUE)
  stat.dt<-data.table(cohort=chrt,pval=tmp.p$p.value,
                      change=median(tmp.dat$Xa-tmp.dat$`autosomal disomy`,na.rm=TRUE),
                      comparison="X vs autosomal disomy")
  x.auto.stat<-rbind(x.auto.stat,stat.dt)
  # }
}

x.auto.stat$padj<-p.adjust(x.auto.stat$pval,method="fdr")

## test if X, xa or xi have significant differences in mutation burden from
## each other or autosomes

xi.mut.rate.plot[,obs:=seq(1,.N),by=c("group","cohort")]
xi.mut.rate.plot$group_label<-xi.mut.rate.plot$group
xi.mut.rate.plot$group_label[xi.mut.rate.plot$group_label%in%c("autosomal disomy")]<-"autosomes"

xi.mut.rate.max<-xi.mut.rate.plot[xi.mut.rate.plot$group%in%c("X",
                                                              "autosomal disomy"),max(V1),by=c("cohort")]
signif_df <- data.frame(
  cohort_label_factor = unique(xi.mut.rate.plot$cohort[xi.mut.rate.plot$group%in%
                                                         c("X","autosomal disomy")]),
  cohort=unique(xi.mut.rate.plot$cohort[xi.mut.rate.plot$group%in%
                                          c("X","autosomal disomy")]),
  x_start = rep(1,length(unique(xi.mut.rate.plot$cohort[xi.mut.rate.plot$group%in%
                                                          c("X","autosomal disomy")]))), # X position of the asterisk,
  x_end = rep(2,length(unique(xi.mut.rate.plot$cohort[xi.mut.rate.plot$group%in%
                                                        c("X","autosomal\ndisomy")]))),
  y_pos = xi.mut.rate.max$V1+1, # Y position of the asterisk above the bars
  label = rep("*",length(unique(xi.mut.rate.plot$cohort[xi.mut.rate.plot$group%in%
                                                          c("X","autosomal disomy")]))) # The significance label
)

xi.mut.rate.plot
ggplot(xi.mut.rate.plot[xi.mut.rate.plot$group_label%in%
                          c("X","autosomes")&
                          xi.mut.rate.plot$cohort%in%
                          x.auto.stat$cohort[x.auto.stat$padj<0.1&
                                               x.auto.stat$comparison%in%c("X vs autosomal disomy")]], aes(
                                                 y=V1,
                                                 x=group_label#,
                                                 #fill=sex
                                               )) +
  geom_violin(draw_quantiles = c(0.25, 0.5, 0.75),
              adjust=10,
              drop=FALSE)+
  #geom_boxplot(outlier.shape=NA,outliers=FALSE)+
  # geom_segment(data = signif_df, aes(x = x_start, xend = x_end, y = y_pos, yend = y_pos)) +
  # # Add the asterisk (geom_text)
  # geom_text(data = signif_df, aes(x = (x_start+x_end) / 2, y = y_pos, label = label),
  #           vjust = 0)+
  # geom_point(#position=position_jitter(width=0.025)
  #            )+
  #geom_line(aes(group = obs)) +
  theme_classic()+
  facet_wrap(~cohort,scales="free_y")+
  #coord_cartesian(ylim = c(NA, quantile(xi.mut.rate.plot$V1, 0.75) * 1.05))+
  theme(axis.text.x=element_text(size=6,color="black",
                                 angle=45,hjust=1),
        axis.text.y=element_text(size=6,color="black"),
        axis.title=element_text(size=6,color="black"),
        legend.text=element_text(size=6),
        legend.title=element_text(size=6),
        strip.text=element_text(size=6,
                                margin = margin(t = 3, r = 0, b = 0, l = 0, unit = "pt")),
        strip.background = element_blank())+
  scale_y_continuous(guide = guide_axis(check.overlap = TRUE))+
  ylab('mutations per megabase')+
  xlab('Cohort')
ggsave("/czlab/mleventh/TCGA_phase/snv_associations/plots/Xi_mutation_burden_by_cohort_vs_auto_del_x_only_fixval_disomy_bottles_recover_update.pdf",
       width=3.645833,height=2.1454)
ggsave("/czlab/mleventh/TCGA_phase/snv_associations/plots/Xi_mutation_burden_by_cohort_vs_auto_del_x_only_fixval_disomy_bottles_recover_update.png",
       width=3.645833,height=2.1454)

## if X mutation rate is comparable to the autosomal monosomies
xi.mut.rate.mono<-xi.mut.rate.plot
xa.mono<-xa.mut.plot

xa.mono<-x.mut.xi.status[x.mut.xi.status$Tumor_Sample_Barcode%in%
                           x.mut.xi.status$Tumor_Sample_Barcode[(round(x.mut.xi.status$Xap)==1&
                                                                   round(x.mut.xi.status$Xaq)==1&
                                                                   ((round(x.mut.xi.status$Xip)==0&round(x.mut.xi.status$Xiq)==0)|
                                                                      (is.na(x.mut.xi.status$Xip)&is.na(x.mut.xi.status$Xiq))))&
                                                                  !x.mut.xi.status$Tumor_Sample_Barcode%in%xi.mut.rate.plot$Tumor_Sample_Barcode
                                                                #assignment.table$`Arm-level Xa gain`==0
                           ]&x.mut.xi.status$group%in%c("X","autosomal monosomy")]
xa.mono$group[xa.mono$group%in%c("X")]<-"Xa"

xi.mut.rate.mono<-rbind(xi.mut.rate.plot,xi.m)

# xi.mut.rate.mono<-xi.mut.rate.mono[xi.mut.rate.mono$Tumor_Sample_Barcode%in%
#                                      assignment.table$sample[
#                                        assignment.table$`Gain of Xa`==0&
#                                          assignment.table$`Arm-level Xa gain`==0&
#                                          assignment.table$`Gain of Xi`==0&
#                                          assignment.table$`Arm-level Xi gain`==0&
#                                          assignment.table$`Loss of Xi`==0]]

# xi.mut.rate.mono<-xi.mut.rate.mono[(xi.mut.rate.mono$Tumor_Sample_Barcode%in%
#                                       assignment.table$sample_id[
#                                         assignment.table$Xap==0&
#                                           assignment.table$Xaq==0&
#                                           round(assignment.table$abs2_ploidy_WGS)==2]&
#                                       xi.mut.rate.mono$group%in%c("Xa"))|
#                                      (xi.mut.rate.mono$Tumor_Sample_Barcode%in%
#                                         assignment.table$sample_id[
#                                           assignment.table$Xip==0&
#                                             assignment.table$Xiq==0&
#                                             round(assignment.table$abs2_ploidy_WGS)==2]&
#                                         xi.mut.rate.mono$group%in%c("Xi"))|
#                                      (xi.mut.rate.mono$group%in%c("autosomal\nmonosomy"))
#]

# ggplot(xa.mono[xa.mono$group%in%
#                  c("autosomal\nmonosomy","Xa","Xi"),], aes(
#                    y=V1,
#                    x=group#,
#                    #fill=sex
#                  )) +
#   geom_violin(draw_quantiles = c(0.25, 0.5, 0.75),
#               drop=FALSE,adjust=15)+
#   #geom_point(position=position_jitter(width=0.025))+
#   theme_classic()+
#   facet_wrap(~cohort,scales="free_x")+
#   theme(axis.text.x=element_text(size=6,color="black"),
#         axis.text.y=element_text(size=6,color="black"),
#         axis.title=element_text(size=6,color="black"),
#         legend.text=element_text(size=6),
#         legend.title=element_text(size=6),
#         strip.text=element_text(size=6,
#                                 margin=margin(t = 3, r = 0,
#                                               b = 0, l = 0, unit = "pt")),
#         strip.background = element_blank())+
#   scale_y_continuous(guide = guide_axis(check.overlap = TRUE))+
#   #scale_y_continuous(trans="log10")+
#   ylab('mutations per megabase')+
#   xlab('Cohort')
# ggsave("/czlab/mleventh/TCGA_phase/snv_associations/plots/Xa_mutation_burden_by_cohort_vs_auto_del_x_only_monosomy_fixval_diploid_monofix_bottle.pdf",
#        width=15,height=15)
# ggsave("/czlab/mleventh/TCGA_phase/snv_associations/plots/Xa_mutation_burden_by_cohort_vs_auto_del_x_only_monosomy_fixval_diploid_monofix_bottle.png",
#        width=15,height=15)


xi.mut.rate.mono<-xi.mut.rate.plot
xi.mut.rate.mono$label<-gsub("autosomal monosomy","autosomal\nmonosomy",
                             xi.mut.rate.mono$group)
ggplot(xi.mut.rate.mono[xi.mut.rate.mono$group%in%
                          c("autosomal monosomy","Xa","Xi")&
                          !xi.mut.rate.mono$cohort%in%c("PRAD","TGCT")
                        ,], aes(
                          y=V1,
                          x=label#,
                          #fill=sex
                        )) +
  # geom_violin(draw_quantiles = c(0.25, 0.5, 0.75),
  #             adjust=1,
  #             scale="width",
  #             drop=FALSE#adjust=1e-5,
  #             #trim=TRUE
  #             )+
  geom_boxplot(outliers=FALSE)+
  #geom_point(position=position_jitter(width=0.025))+
  theme_classic()+
  facet_wrap(~cohort,scales="free_y")+
  theme(axis.text.x=element_text(size=6,color="black",
                                 angle=45,hjust=1),
        axis.text.y=element_text(size=6,color="black"),
        axis.title=element_text(size=6,color="black"),
        legend.text=element_text(size=6),
        legend.title=element_text(size=6),
        strip.text=element_text(size=6,
                                margin = margin(t = 3, r = 0, b = 0, l = 0, unit = "pt")),
        strip.background = element_blank())+
  #scale_y_continuous(guide = guide_axis(check.overlap = TRUE))+
  #scale_y_continuous(trans="log10")+
  ylab('mutations per megabase')+
  xlab('Cohort')
ggsave("/czlab/mleventh/TCGA_phase/snv_associations/plots/Xi_mutation_burden_by_cohort_vs_auto_del_x_only_monosomy_fixval_diploid_bottles_recover_update.pdf",
       width=dev.size()[1],height=dev.size()[2])
ggsave("/czlab/mleventh/TCGA_phase/snv_associations/plots/Xi_mutation_burden_by_cohort_vs_auto_del_x_only_monosomy_fixval_diploid_bottles_recover_update.png",
       width=dev.size()[1],height=dev.size()[2])

## plot all together
ggplot(xi.mut.rate.mono[xi.mut.rate.mono$group%in%
                          c("autosomal monosomy","Xa","Xi")&
                          !xi.mut.rate.mono$cohort%in%c("PRAD","TGCT")
                        ,], aes(
                          y=V1,
                          x=label#,
                          #fill=sex
                        )) +
  # geom_violin(draw_quantiles = c(0.25, 0.5, 0.75),
  #             adjust=1,
  #             drop=TRUE#adjust=1e-5,
  #             #trim=TRUE
  # )+
  geom_boxplot(outliers=FALSE)+
  #geom_point(position=position_jitter(width=0.025))+
  theme_classic()+
  theme(axis.text.x=element_text(size=6,color="black"),
        axis.text.y=element_text(size=6,color="black"),
        axis.title=element_text(size=6,color="black"),
        legend.text=element_text(size=6),
        legend.title=element_text(size=6),
        strip.text=element_text(size=6,
                                margin = margin(t = 3, r = 0, b = 0, l = 0, unit = "pt")),
        strip.background = element_blank())+
  #scale_y_continuous(guide = guide_axis(check.overlap = TRUE))+
  #scale_y_continuous(trans="log10")+
  ylab('mutations per megabase')+
  xlab('Cohort')
ggsave("/czlab/mleventh/TCGA_phase/snv_associations/plots/Xi_mutation_burden_together_vs_auto_del_x_only_monosomy_fixval_diploid_bottles_recover_update.pdf",
       width=3.8907,height=2.9779)
ggsave("/czlab/mleventh/TCGA_phase/snv_associations/plots/Xi_mutation_burden_together_vs_auto_del_x_only_monosomy_fixval_diploid_bottles_recover_update.png",
       width=3.8907,height=2.9779)

## plot predicted values and observed values in same plot

## autosomal disomy and disomic X
disomy.observe<-x.mut.xi.status[x.mut.xi.status$Tumor_Sample_Barcode%in%
                                  x.mut.xi.status$Tumor_Sample_Barcode[(x.mut.xi.status$sex%in%c("female")&
                                                                          round(x.mut.xi.status$Xap)==1&
                                                                          round(x.mut.xi.status$Xaq)==1&
                                                                          round(x.mut.xi.status$Xip)==1&
                                                                          round(x.mut.xi.status$Xiq)==1)]&
                                  x.mut.xi.status$group%in%c("autosomal disomy","X")]
disomy.observe$plot_label<-disomy.observe$group
disomy.observe$plot_label[disomy.observe$group%in%c("X")]<-"Disomic X"

## monosomic burdens
pred.burd<-xi.mut.rate.mono[xi.mut.rate.mono$group%in%
                              c("autosomal monosomy","Xa","Xi")&
                              !xi.mut.rate.mono$cohort%in%c("PRAD","TGCT")
                            ,]

pred.burd$plot_label<-pred.burd$group
pred.burd$plot_label[pred.burd$group%in%c("Xa")]<-"Predicted female Xa"
pred.burd$plot_label[pred.burd$group%in%c("Xi")]<-"Predicted female Xi"

## observed Xa monosomy
obs.xa<-xa.mut.plot.male[xa.mut.plot.male$group%in%c("X")]
obs.xa$plot_label<-"Male Xa"

combined.plot<-rbind(disomy.observe,pred.burd,obs.xa,fill=TRUE)

combined.plot$factor_label<-sub(" ","\n",combined.plot$plot_label)
combined.plot$factor_label[combined.plot$factor_label%in%c("Disomic\nX")]<-"Disomic X"
combined.plot$factor_label<-factor(combined.plot$factor_label,
                                   levels=c("autosomal\ndisomy","Disomic X",
                                            "autosomal\nmonosomy","Observed\nmale Xa",
                                            "Predicted\nfemale Xa","Predicted\nfemale Xi"))

ggplot(combined.plot, aes(
  y=V1,
  x=factor_label#,
  #fill=sex
)) +
  # geom_violin(draw_quantiles = c(0.25, 0.5, 0.75),
  #             adjust=1,
  #             drop=TRUE#adjust=1e-5,
  #             #trim=TRUE
  # )+
  geom_boxplot(outliers=FALSE)+
  #geom_point(position=position_jitter(width=0.025))+
  theme_classic()+
  theme(axis.text.x=element_text(size=6,color="black"),
        axis.text.y=element_text(size=6,color="black"),
        axis.title=element_text(size=6,color="black"),
        legend.text=element_text(size=6),
        legend.title=element_text(size=6),
        strip.text=element_text(size=6,
                                margin = margin(t = 3, r = 0, b = 0, l = 0, unit = "pt")),
        strip.background = element_blank())+
  #scale_y_continuous(guide = guide_axis(check.overlap = TRUE))+
  #scale_y_continuous(trans="log10")+
  ylab('mutations per megabase')+
  xlab('Chromosome')
ggsave("/czlab/mleventh/TCGA_phase/snv_associations/plots/combined_burdens_malefix.pdf",
       width=3.7502,height=2.7312)
ggsave("/czlab/mleventh/TCGA_phase/snv_associations/plots/combined_burdens_malefix.png",
       width=3.7502,height=2.7312)

## make as separate plots for male and female
ggplot(disomy.observe, aes(
  y=V1,
  x=group#,
  #fill=sex
)) +
  # geom_violin(draw_quantiles = c(0.25, 0.5, 0.75),
  #             adjust=1,
  #             drop=TRUE#adjust=1e-5,
  #             #trim=TRUE
  # )+
  geom_boxplot(outliers=FALSE)+
  #geom_point(position=position_jitter(width=0.025))+
  theme_classic()+
  theme(axis.text.x=element_text(size=6,color="black"),
        axis.text.y=element_text(size=6,color="black"),
        axis.title=element_text(size=6,color="black"),
        legend.text=element_text(size=6),
        legend.title=element_text(size=6),
        strip.text=element_text(size=6,
                                margin = margin(t = 3, r = 0, b = 0, l = 0, unit = "pt")),
        strip.background = element_blank())+
  #scale_y_continuous(guide = guide_axis(check.overlap = TRUE))+
  #scale_y_continuous(trans="log10")+
  ylab('mutations per megabase')+
  xlab('Chromosome')
ggsave("/czlab/mleventh/TCGA_phase/snv_associations/plots/sep_burden_femaleX.pdf",
       width=1.24032,height=2.7312)
ggsave("/czlab/mleventh/TCGA_phase/snv_associations/plots/sep_burden_femaleX.png",
       width=1.24032,height=2.7312)

## also remove the predictions altogether and just have the empirically observed Xa and Xi
female.xa<-x.mut.xi.status[x.mut.xi.status$Tumor_Sample_Barcode%in%
                             x.mut.xi.status$Tumor_Sample_Barcode[(x.mut.xi.status$sex%in%c("female")&
                                                                     round(x.mut.xi.status$Xap)==1&
                                                                     round(x.mut.xi.status$Xaq)==1&
                                                                     round(x.mut.xi.status$Xip)==0&
                                                                     round(x.mut.xi.status$Xiq)==0)]&
                             x.mut.xi.status$group%in%c("autosomal monosomy","X")]
female.xa$plot_label<-female.xa$group
female.xa$plot_label[female.xa$group%in%c("X")]<-"Female Xa"

combined.plot<-rbind(female.xa,obs.xa)
ggplot(combined.plot, aes(
  y=V1,
  x=plot_label#,
  #fill=sex
)) +
  # geom_violin(draw_quantiles = c(0.25, 0.5, 0.75),
  #             adjust=1,
  #             drop=TRUE#adjust=1e-5,
  #             #trim=TRUE
  # )+
  geom_boxplot(outliers=FALSE)+
  #geom_point(position=position_jitter(width=0.025))+
  theme_classic()+
  theme(axis.text.x=element_text(size=6,color="black"),
        axis.text.y=element_text(size=6,color="black"),
        axis.title=element_text(size=6,color="black"),
        legend.text=element_text(size=6),
        legend.title=element_text(size=6),
        strip.text=element_text(size=6,
                                margin = margin(t = 3, r = 0, b = 0, l = 0, unit = "pt")),
        strip.background = element_blank())+
  #scale_y_continuous(guide = guide_axis(check.overlap = TRUE))+
  #scale_y_continuous(trans="log10")+
  ylab('mutations per megabase')+
  xlab('Chromosome')
ggsave("/czlab/mleventh/TCGA_phase/snv_associations/plots/sep_burden_Xa.pdf",
       width=1.86048,height=2.7312)
ggsave("/czlab/mleventh/TCGA_phase/snv_associations/plots/sep_burden_Xa.png",
       width=1.86048,height=2.7312)

intersec.pats<-intersect(xi.mut.rate.mono$Tumor_Sample_Barcode[
  xi.mut.rate.mono$group%in%c("autosomal monosomy")],
  xi.mut.rate.mono$Tumor_Sample_Barcode[
    xi.mut.rate.mono$group%in%c("Xa")])
intersec.pats.xi<-intersect(xi.mut.rate.mono$Tumor_Sample_Barcode[
  xi.mut.rate.mono$group%in%c("autosomal monosomy")],
  xi.mut.rate.mono$Tumor_Sample_Barcode[
    xi.mut.rate.mono$group%in%c("Xi")])
intersec.pats.x<-intersect(xi.mut.rate.mono$Tumor_Sample_Barcode[
  xi.mut.rate.mono$group%in%c("Xa")],
  xi.mut.rate.mono$Tumor_Sample_Barcode[
    xi.mut.rate.mono$group%in%c("Xi")])
test.psa<-wilcox.test(xi.mut.rate.mono$V1[xi.mut.rate.mono$group%in%c("autosomal monosomy")],
                      xi.mut.rate.mono$V1[xi.mut.rate.mono$group%in%c("Xa")])$p.value
test.psi<-wilcox.test(xi.mut.rate.mono$V1[xi.mut.rate.mono$group%in%c("autosomal monosomy")],
                      xi.mut.rate.mono$V1[xi.mut.rate.mono$group%in%c("Xi")])$p.value
test.psx<-wilcox.test(xi.mut.rate.mono$V1[xi.mut.rate.mono$group%in%c("Xa")],
                      xi.mut.rate.mono$V1[xi.mut.rate.mono$group%in%c("Xi")])$p.value

adj.p<-p.adjust(c(test.psa,test.psi,test.psx),method="fdr")

test.psa<-wilcox.test(xi.mut.rate.plot$V1[xi.mut.rate.plot$group%in%c("autosomal monosomy")&
                                            xi.mut.rate.plot$Tumor_Sample_Barcode%in%intersec.pats],
                      xi.mut.rate.plot$V1[xi.mut.rate.plot$group%in%c("Xa")&
                                            xi.mut.rate.plot$Tumor_Sample_Barcode%in%intersec.pats],paired=TRUE)$p.value
test.psi<-wilcox.test(xi.mut.rate.plot$V1[xi.mut.rate.plot$group%in%c("autosomal monosomy")&
                                            xi.mut.rate.plot$Tumor_Sample_Barcode%in%intersec.pats],
                      xi.mut.rate.plot$V1[xi.mut.rate.plot$group%in%c("Xi")&
                                            xi.mut.rate.plot$Tumor_Sample_Barcode%in%intersec.pats],paired=TRUE)$p.value
test.psx<-wilcox.test(xi.mut.rate.plot$V1[xi.mut.rate.plot$group%in%c("Xa")&
                                            xi.mut.rate.plot$Tumor_Sample_Barcode%in%intersec.pats.x],
                      xi.mut.rate.plot$V1[xi.mut.rate.plot$group%in%c("Xi")&
                                            xi.mut.rate.plot$Tumor_Sample_Barcode%in%intersec.pats.x],paired=TRUE)$p.value

adj.p<-p.adjust(c(test.psa,test.psi,test.psx),method="fdr")
x.auto.stat<-data.table()

for(chrt in unique(xi.mut.rate.mono$cohort)){
  
  if(length(which(xi.mut.rate.mono$label%in%c("autosomal\nmonosomy")&
                  xi.mut.rate.mono$cohort%in%c(chrt)))>0&
     length(which(
       xi.mut.rate.mono$group%in%c("Xa","Xi")&
       xi.mut.rate.mono$cohort%in%c(chrt)))>0){
    tmp.samples.mono<-unique(xi.mut.rate.mono$Tumor_Sample_Barcode[
      xi.mut.rate.mono$label%in%c("autosomal\nmonosomy")&
        xi.mut.rate.mono$cohort%in%c(chrt)])
    tmp.samples.x<-unique(xi.mut.rate.mono$Tumor_Sample_Barcode[
      xi.mut.rate.mono$group%in%c("X")&
        xi.mut.rate.mono$cohort%in%c(chrt)])
    intersect.samples<-dplyr::intersect(tmp.samples.mono,tmp.samples.x)
    
    tmp.dat<-xi.mut.rate.mono[xi.mut.rate.mono$cohort%in%c(chrt)&
                                xi.mut.rate.mono$Tumor_Sample_Barcode%in%
                                intersect.samples
    ]
    
    res<-tidyr::pivot_wider(tmp.dat[,c("Tumor_Sample_Barcode","label","V1")],
                            names_from = label,values_from = c(V1),
                            values_fn=median)
    
    tmp.dat<-res
    # if(length(which(tmp.dat$sex%in%c("female")))>0&
    #    length(which(tmp.dat$sex%in%c("male")))>0){
    # tmp.p<-wilcox.test(tmp.dat$X,
    #                    tmp.dat[["autosomal\nmonosomy"]],
    #                    paired=FALSE)
    # stat.dt<-data.table(cohort=chrt,pval=tmp.p$p.value,
    #                     change=median(tmp.dat$X-tmp.dat[["autosomal\nmonosomy"]],
    #                                   na.rm=TRUE),
    #                     comparison="X vs auto")
    # x.auto.stat<-rbind(x.auto.stat,stat.dt)
    
    tmp.p<-wilcox.test(tmp.dat$Xa,
                       tmp.dat[["autosomal\nmonosomy"]],
                       paired=FALSE)
    stat.dt<-data.table(cohort=chrt,pval=tmp.p$p.value,
                        change=median(tmp.dat$Xa-tmp.dat[["autosomal\nmonosomy"]],
                                      na.rm=TRUE),
                        comparison="Xa vs auto")
    x.auto.stat<-rbind(x.auto.stat,stat.dt)
    
    tmp.p<-wilcox.test(tmp.dat$Xi,
                       tmp.dat[["autosomal\nmonosomy"]],
                       paired=FALSE)
    stat.dt<-data.table(cohort=chrt,pval=tmp.p$p.value,
                        change=median(tmp.dat$Xi-tmp.dat[["autosomal\nmonosomy"]],
                                      na.rm=TRUE),
                        comparison="Xi vs auto")
    x.auto.stat<-rbind(x.auto.stat,stat.dt)
    
    tmp.p<-wilcox.test(tmp.dat$Xi,
                       tmp.dat$Xa,
                       paired=FALSE)
    stat.dt<-data.table(cohort=chrt,pval=tmp.p$p.value,
                        change=median(tmp.dat$Xi-tmp.dat$Xa,
                                      na.rm=TRUE),
                        comparison="Xi vs Xa")
    x.auto.stat<-rbind(x.auto.stat,stat.dt)
  }
  
  # if(!chrt%in%c("DLBC")){
  #   tmp.samples.mono<-unique(xa.mono$Tumor_Sample_Barcode[
  #     xa.mono$group%in%c("autosomal disomy")&
  #       xa.mono$cohort%in%c(chrt)])
  #   tmp.samples.x<-unique(xa.mono$Tumor_Sample_Barcode[
  #     xa.mono$group%in%c("X")&
  #       xa.mono$cohort%in%c(chrt)])
  #   intersect.samples<-dplyr::intersect(tmp.samples.mono,tmp.samples.x)
  # 
  #   tmp.dat<-xa.mono[xa.mono$cohort%in%c(chrt)&
  #                      xa.mono$Tumor_Sample_Barcode%in%
  #                      intersect.samples]
  # 
  #   res<-tidyr::pivot_wider(tmp.dat[,c("Tumor_Sample_Barcode","group","V1")],
  #                    names_from = group,values_from = c(V1),
  #                    values_fn=median)
  # 
  #   tmp.dat<-res
  # 
  #   #tmp.dat<-xa.mono[xa.mono$cohort%in%c(chrt)]
  #   tmp.p<-wilcox.test(tmp.dat$X,
  #                      tmp.dat[["autosomal disomy"]],
  #                      paired=TRUE)
  #   stat.dt<-data.table(cohort=chrt,pval=tmp.p$p.value,
  #                       change=median(tmp.dat$X-tmp.dat[["autosomal disomy"]]),
  #                       comparison="X vs auto male")
  #   x.auto.stat<-rbind(x.auto.stat,stat.dt)
  # }
  
  # }
}

x.auto.stat$padj<-p.adjust(x.auto.stat$pval,method="fdr")
