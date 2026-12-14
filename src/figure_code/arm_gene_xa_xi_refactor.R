library(data.table)
library(ggplot2)
library(ComplexHeatmap)
library(circlize)
library(glue)
library(optparse)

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

random_mat = function(nr) {
  m = matrix(rnorm(10*nr), nc = 10)
  colnames(m) = letters[1:10]
  return(m)
}

multi_heatmap_convert<-function(nrow1=10,nrow2=20,row_height=5){
  ## to test linear relationship can keep the matrix small,
  ## the row heights are what should vary with respect to a fixed height
  y = NULL
  for(nr in c(nrow1, nrow2)) {
    ht = draw(Heatmap(random_mat(nr), height = unit(row_height, "mm")*nr#, 
                      #column_title = "foo", # one line text
                      #top_annotation = HeatmapAnnotation(bar = 1:10)
    ))
    ht_height = sum(component_height(ht)) + unit(4, "mm")
    ht_height = convertHeight(ht_height, "inch", valueOnly = TRUE)
    y = c(y, ht_height)
  }
  
  x=c(nrow1,nrow2)
  reg.res<-lm(y~x)
  
  reg.out<-data.table(intercept=unlist(reg.res$coefficients[1]),
                      slope=unlist(reg.res$coefficients[2]))
  
  return(reg.out)
}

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

c25.vec <- c("black",
             "dodgerblue2", #"#E31A1C", # red
             "green4",
             "#6A3D9A", # purple
             "#FF7F00", # orange
             "gold1",
             "skyblue2", "#FB9A99", # lt pink
             "palegreen2",
             "#CAB2D6", # lt purple
             "#FDBF6F", # lt orange
             "gray70", "khaki2",
             "maroon", "orchid1", "deeppink1", "blue1", "steelblue4",
             "darkturquoise", "green1", "yellow4", "yellow3",
             "darkorange4", "brown","#1F77B4", "#9edae5","#8c564b","#17becf",
             "#f7b6d2"
)

cohort.list<-c("ACC","BLCA","LGG","BRCA","CESC","CHOL","CRC","ESCA","GBM",
               "HNSC","KICH","KIRC","KIRP","LIHC","LUAD","LUSC","DLBC","MESO",
               "OV","PAAD","PCPG","SARC","SKCM",
               "PRAD",
               "STAD","TGCT","THYM","THCA","UCS","UCEC","UVM")

arm.xa<-data.table()
arm.xi<-data.table()
for(i in 1:length(cohort.list)){
  if(file.exists(paste0("/czdata/mleventh/TCGA_phase/",
                        cohort.list[i],
                        "/gistic/gistic_outs/Xa/review/",cohort.list[i],
                        ".broad.ta_05.td_1.brlen_0.5.conf_75.broad_significance_results.txt"))){
    arm.gains.xa<-fread(paste0("/czdata/mleventh/TCGA_phase/",
                               cohort.list[i],
                               "/gistic/gistic_outs/Xa/review/",cohort.list[i],
                               ".broad.ta_05.td_1.brlen_0.5.conf_75.broad_significance_results.txt"))
    arm.gains.xa$cohort<-cohort.list[i]
    arm.xa<-rbind(arm.xa,arm.gains.xa)
  }
  
  if(file.exists(paste0("/czdata/mleventh/TCGA_phase/",
                        cohort.list[i],
                        "/gistic/gistic_outs/Xi/review/",cohort.list[i],
                        ".broad.ta_05.td_1.brlen_0.5.conf_75.broad_significance_results.txt"))){
    arm.gains.xi<-fread(paste0("/czdata/mleventh/TCGA_phase/",
                               cohort.list[i],
                               "/gistic/gistic_outs/Xi/review/",cohort.list[i],
                               ".broad.ta_05.td_1.brlen_0.5.conf_75.broad_significance_results.txt"))
    arm.gains.xi$cohort<-cohort.list[i]
    arm.xi<-rbind(arm.xi,arm.gains.xi)
  }
}

gene.counts<-arm.xa[!duplicated(arm.xa[,c("Arm","# Genes")])&
                      !grepl("X",arm.xa$Arm)]

gene.mat<-tidyr::pivot_wider(gene.counts[,c("cohort","Arm","# Genes")],names_from=c("Arm"),
                             values_from=c("# Genes"))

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
                        "/AS_CN_analyze/review/median_CN_by_sample_chr_armfemale.txt"))){
    female.arm<-fread(paste0("/czlab/mleventh/TCGA_phase/",cohort,
                             "/AS_CN_analyze/review/median_CN_by_sample_chr_armfemale.txt"))
    female.arm$cohort<-cohort
  }else{
    female.arm<-data.table()
  }
  
  if(file.exists(paste0("/czlab/mleventh/TCGA_phase/",cohort,
                        "/AS_CN_analyze/review/median_CN_by_sample_chr_armmale.txt"))){
    male.arm<-fread(paste0("/czlab/mleventh/TCGA_phase/",cohort,
                           "/AS_CN_analyze/review/median_CN_by_sample_chr_armmale.txt"))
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
total.count<-as.data.table(dat.mat.a)[,.N,by=c("cohort")]

autosome.order<-c("1p","1q","2p","2q","3p","3q","4p","4q","5p","5q",
                  "6p","6q","7p","7q","8p","8q","9p","9q",
                  "10p","10q","11p","11q","12p","12q","13q","14q","15q",
                  "16p","16q","17p","17q","18p","18q","19p","19q",
                  "20p","20q","21q","22q")
## hierarchcically cluster by X chromosome
auto.medians<-matrixStats::rowMedians(data.matrix(cbind(dat.mat.a[,4:(ncol(dat.mat.a)-2)],
                                                        dat.mat.b[dat.mat.b$sample_id%in%
                                                                    dat.mat.a$sample_id,4:(ncol(dat.mat.b)-2)])),na.rm=TRUE)
auto.medians.combine<-matrixStats::rowMedians(data.matrix(dat.mat.a[,4:(ncol(dat.mat.a)-2)]+
                                                            dat.mat.b[dat.mat.b$sample_id%in%
                                                                        dat.mat.a$sample_id,4:(ncol(dat.mat.b)-2)]),na.rm=TRUE)
auto.stdev<-apply(data.matrix(dat.mat.a[,4:(ncol(dat.mat.a)-2)]+
                                dat.mat.b[dat.mat.b$sample_id%in%
                                            dat.mat.a$sample_id,4:(ncol(dat.mat.b)-2)]),1,stats::mad,
                  na.rm=TRUE)
auto.hap.stdev<-apply(data.matrix(cbind(dat.mat.a[,4:(ncol(dat.mat.a)-2)],
                                        dat.mat.b[dat.mat.b$sample_id%in%
                                                    dat.mat.a$sample_id,4:(ncol(dat.mat.b)-2)])),1,stats::mad,
                      na.rm=TRUE)

## count number of aneuploidies per cohort and aggregate
autosome.order<-c("1p","1q","2p","2q","3p","3q","4p","4q","5p","5q",
                  "6p","6q","7p","7q","8p","8q","9p","9q",
                  "10p","10q","11p","11q","12p","12q","13q","14q","15q",
                  "16p","16q","17p","17q","18p","18q","19p","19q",
                  "20p","20q","21q","22q"#,"PAR1","PAR2"
)
combine.auto<-dat.mat.a[,
                        4:(ncol(dat.mat.a))]+dat.mat.b[dat.mat.b$sample_id%in%
                                                         dat.mat.a$sample_id,4:(ncol(dat.mat.b))]
auto.bool.gain<-(round(combine.auto)>round((auto.medians.combine+auto.stdev)))
auto.bool.dt<-as.data.table(auto.bool.gain)
#auto.bool.dt$autosome<-apply(auto.bool.dt,1,any)
auto.bool.dt$cohort<-dat.mat.a$cohort
auto.bool.dt$sex<-sex.rows

gain.mat.auto<-auto.bool.dt[,lapply(.SD,sum,na.rm=TRUE),by=c("cohort","sex"),
                            .SDcols=colnames(auto.bool.dt)[
                              !colnames(auto.bool.dt)%in%c("cohort","sex")]]
# gain.mat.auto<-auto.bool.dt[,lapply(.SD,sum,na.rm=TRUE),by=c("cohort","sex"),
#                             .SDcols=c("autosome")]
gain.mat.auto<-merge(gain.mat.auto,total.count,by=c("cohort"))

gain.prop.auto<-gain.mat.auto[,.SD/N,by=c("cohort","sex"),.SDcols=colnames(auto.bool.dt)[
  !colnames(auto.bool.dt)%in%c("cohort","N","sex")]]

#gain.prop.auto<-gain.mat.auto[,.SD/N,by=c("cohort","sex"),.SDcols=c("autosome")]

combine.x<-dat.mat.X[dat.mat.X$sample_id%in%
                       dat.mat.a$sample_id,c("Xap","Xaq")]
x.bool.gain<-(round(combine.x)>round(auto.medians+auto.hap.stdev))
x.bool.dt<-as.data.table(x.bool.gain)
x.bool.dt$cohort<-dat.mat.a$cohort
x.bool.dt$X<-x.bool.dt$Xap|x.bool.dt$Xaq
x.bool.dt$sex<-sex.rows

gain.mat.x<-x.bool.dt[,lapply(.SD,sum,na.rm=TRUE),by=c("cohort","sex"),
                      .SDcols=colnames(x.bool.dt)[
                        !colnames(x.bool.dt)%in%c("cohort","sex")]]

gain.mat.x<-merge(gain.mat.x,total.count,by=c("cohort"))

gain.prop.x<-gain.mat.x[,.SD/N,by=c("cohort","sex"),.SDcols=colnames(x.bool.dt)[
  !colnames(x.bool.dt)%in%c("cohort","N","sex")]]

gain.prop.x.tot<-merge(gain.prop.x,total.count,by=c("cohort"))
# x.median.dt<-data.table(cohort=gain.prop.x.tot$cohort,
#                         median=gain.prop.x.tot$X,
#                         sex=gain.prop.x.tot$sex,
#                         group="X",
#                         total_count=gain.prop.x.tot$N)

x.median.dt<-tidyr::pivot_longer(gain.prop.x.tot[,!colnames(gain.prop.x.tot)%in%
                                                   c("X"),with=FALSE],
                                 cols=all_of(c("Xap","Xaq")),
                                 values_to="median",names_to="group")

gain.prop.auto.tot<-merge(gain.prop.auto,total.count,by=c("cohort"))
# auto.median.dt<-data.table(cohort=gain.prop.auto.tot$cohort,
#                            median=matrixStats::rowMedians(data.matrix(gain.prop.auto.tot[,
#                                                                                          3:(ncol(gain.prop.auto.tot)-1)]),
#                                                           na.rm=TRUE),
#                            sex=gain.prop.auto.tot$sex,
#                            group="autosome",
#                            total_count=gain.prop.x.tot$N)

auto.median.dt<-tidyr::pivot_longer(gain.prop.auto,cols=all_of(autosome.order),
                                    values_to="proportion")

auto.median.gc<-merge(auto.median.dt,gene.counts[,c("Arm","# Genes")],by.x=c("name"),
                      by.y="Arm")

reg.dt<-data.table()

n.genes.x<-arm.xa[!duplicated(arm.xa[,c("Arm","# Genes")])&
                    grepl("X",arm.xa$Arm)]
for(chrt in unique(auto.median.gc$cohort)){
  tmp.dat<-auto.median.gc[auto.median.gc$cohort%in%c(chrt),]
  reg.out<-lm(proportion~`# Genes`,data=tmp.dat)
  
  tmp.reg.dt<-data.table(cohort=chrt,coef=as.numeric(reg.out$coefficients[2]),
                         intercept=as.numeric(reg.out$coefficients[1]))
  
  tmp.x.res<-data.table(cohort=chrt,group=n.genes.x$Arm,
                        median=tmp.reg.dt$intercept+tmp.reg.dt$coef*n.genes.x$`# Genes`,
                        sex="autosome",
                        total_count=total.count$N[total.count$cohort%in%c(chrt)])
  reg.dt<-rbind(reg.dt,tmp.x.res)
}

reg.dt$group[reg.dt$group%in%c("Xp")]<-"Xap expected"
reg.dt$group[reg.dt$group%in%c("Xq")]<-"Xaq expected"

## statistically test enrichment

colnames(x.median.dt)[colnames(x.median.dt)%in%c("N")]<-"total_count"
plot.dt<-rbind(x.median.dt,reg.dt)

stat.dt<-data.table()
for(chrt in unique(plot.dt$cohort)){
  for(grp in c("Xap","Xaq")){
    xa.sub<-gain.mat.x[gain.mat.x$cohort%in%c(chrt),]
    
    xa.tmp<-data.table(value=sum(xa.sub[[grp]]),
                       N=unique(xa.sub$N))
    
    # auto.sub<-plot.dt[plot.dt$cohort%in%c(chrt)&
    #                     plot.dt$group%in%c("autosome")]
    
    auto.sub<-plot.dt[plot.dt$cohort%in%c(chrt)&
                        plot.dt$group%in%c(paste0(grp," expected")),]
    
    auto.tmp<-data.table(value=sum(auto.sub$median))
    
    binom.out<-binom.test(xa.tmp$value,xa.tmp$N,auto.tmp$value)$p.value
    effect.size<-log2(xa.tmp$value/xa.tmp$N)-log2(auto.tmp)
    
    tmp.out<-data.table(cohort=chrt,group=grp,pval=binom.out,effectsize=unlist(effect.size))
    stat.dt<-rbind(stat.dt,tmp.out)
  }
}

stat.dt$padj<-p.adjust(stat.dt$pval,method="fdr")
c25 <- c("grey",
         "#d62728",
         "#ff9896" 
)

plot.dt$cohort_label<-paste0(plot.dt$cohort,"\nN=",
                             plot.dt$total_count)

plot.dt<-as.data.table(plot.dt)
plot.dt[,"total_val":=sum(median),by=c("cohort","group")]

plot.dt$cohort_label_factor<-factor(plot.dt$cohort_label,
                                    levels=unique(plot.dt$cohort_label[order(
                                      pmax(plot.dt$total_val[plot.dt$group%in%c("Xap","Xaq")],
                                           na.rm=TRUE),
                                      decreasing=TRUE)]))

plot.dt$cohort_label_factor<-factor(plot.dt$cohort_label,
                                    levels=c("TGCT\nN=251","CRC\nN=442","DLBC\nN=42",
                                             "CESC\nN=258","LIHC\nN=301","THYM\nN=106",
                                             "SARC\nN=212","HNSC\nN=430","LUAD\nN=381",
                                             "KIRP\nN=200","SKCM\nN=390","BRCA\nN=704",
                                             "UCEC\nN=400","OV\nN=260","PRAD\nN=369",
                                             "ACC\nN=64","GBM\nN=324","ESCA\nN=79",
                                             "STAD\nN=409","UCS\nN=47","BLCA\nN=396",
                                             "KIRC\nN=85","PAAD\nN=165","LUSC\nN=302",
                                             "MESO\nN=70","KICH\nN=84","LGG\nN=411",
                                             "THCA\nN=313","PCPG\nN=159","CHOL\nN=40",
                                             "UVM\nN=67"))

plot.dt.sig<-plot.dt[plot.dt$cohort%in%stat.dt$cohort[stat.dt$padj<0.1],]

plot.dt.total<-plot.dt.sig[,sum(median),by=c("cohort","group")]

plot.dt.max<-plot.dt.total[,max(V1),by=c("cohort")]

plot.dt.sig.xap<-plot.dt.sig[plot.dt.sig$group%in%c("Xap"),]
plot.dt.sig.xaq<-plot.dt.sig[plot.dt.sig$group%in%c("Xaq"),]

plot.dt$chr_facet<-gsub(" expected","",plot.dt$group)
plot.dt$exp_group<-"observed"
plot.dt$exp_group[grep("expected",plot.dt$group)]<-"expected"


## more than expectation
ggplot(plot.dt[plot.dt$cohort%in%
                 stat.dt$cohort[stat.dt$padj<0.1&
                                  stat.dt$effectsize>0],], aes(fill=sex, 
                    y=median, 
                    x=exp_group)) + 
  geom_bar(position="stack", stat="identity") +
  theme_classic()+
  #facet_wrap(~ cohort) +
  #facet_wrap(~cohort_label_factor+chr_facet,nrow=2)+
  ggh4x::facet_nested_wrap(~cohort_label_factor+chr_facet,nrow=3,
                           )+
  scale_fill_manual("sex",
                    values=c25)+
  # scale_fill_manual("Xa:Xi ratio",
  #                   breaks = c("1:1","1:0","1:2",
  #                              "2:0","2:1","2:2","3:1","4:0"),
  #                   values = c("#1F77B4", "#FF7F0E","#8c564b","#17becf",
  #                              "#f7b6d2","#bcbd22","#7f7f7f","#9edae5"))+
  theme(axis.text.x=element_text(size=6,color="black",
                                 angle=30,hjust=1
  ),
  axis.text.y=element_text(size=6,color="black"),
  axis.title=element_text(size=6,color="black"),
  legend.text=element_text(size=6),
  legend.title=element_text(size=6),
  strip.text=element_text(size=6,
                          margin = margin(t = 0, r = 0, b = 0, l = 0, unit = "lines")),
  #strip.background = element_blank(),
  strip.placement = "outside",
  strip.background = element_rect(fill = NA, color = "white"),
  panel.spacing.y = unit(.01,"cm"),
  #panel.spacing.x = unit(c(0,2),"cm"),
  legend.key.size = unit(0.5, "cm")
  )+
  scale_y_continuous(expand = expansion(mult = c(0, 0.2)))+
  ylab('Proportion of tumors with gain')+
  xlab('Cohort')
ggsave("/czlab/mleventh/TCGA_phase/prop_xa_gain_all_auto_gain_regression_gain_only.pdf",
       width=4.541667,height=2.208333)
ggsave("/czlab/mleventh/TCGA_phase/prop_xa_gain_all_auto_gain_regression_gain_only.png",
       width=4.541667,height=2.208333)

## less than expectation
ggplot(plot.dt[plot.dt$cohort%in%
                 stat.dt$cohort[stat.dt$padj<0.1&
                                  stat.dt$effectsize<0]&
                 !plot.dt$cohort%in%c("LUAD"),], aes(fill=sex, 
                                                               y=median, 
                                                               x=exp_group)) + 
  geom_bar(position="stack", stat="identity") +
  theme_classic()+
  #facet_wrap(~ cohort) +
  #facet_wrap(~cohort_label_factor+chr_facet,nrow=2)+
  ggh4x::facet_nested_wrap(~cohort_label_factor+chr_facet,nrow=2,
  )+
  scale_fill_manual("sex",
                    values=c25)+
  # scale_fill_manual("Xa:Xi ratio",
  #                   breaks = c("1:1","1:0","1:2",
  #                              "2:0","2:1","2:2","3:1","4:0"),
  #                   values = c("#1F77B4", "#FF7F0E","#8c564b","#17becf",
  #                              "#f7b6d2","#bcbd22","#7f7f7f","#9edae5"))+
  theme(axis.text.x=element_text(size=6,color="black",
                                 angle=30,hjust=1
  ),
  axis.text.y=element_text(size=6,color="black"),
  axis.title=element_text(size=6,color="black"),
  legend.text=element_text(size=6),
  legend.title=element_text(size=6),
  strip.text=element_text(size=6,
                          margin = margin(t = 0, r = 0, b = 0, l = 0, unit = "lines")),
  #strip.background = element_blank(),
  strip.placement = "outside",
  strip.background = element_rect(fill = NA, color = "white"),
  panel.spacing.y = unit(.01,"cm"),
  #panel.spacing.x = unit(c(0,2),"cm"),
  legend.key.size = unit(0.5, "cm")
  )+
  scale_y_continuous(expand = expansion(mult = c(0, 0.2)))+
  ylab('Proportion of tumors with gain')+
  xlab('Cohort')
ggsave("/czlab/mleventh/TCGA_phase/prop_xa_gain_all_auto_gain_regression_loss_only.pdf",
       width=4.541667,height=2.208333)
ggsave("/czlab/mleventh/TCGA_phase/prop_xa_gain_all_auto_gain_regression_loss_only.png",
       width=4.541667,height=2.208333)

## do Xi loss now
combine.x<-dat.mat.X[dat.mat.X$sample_id%in%
                       dat.mat.a$sample_id[gsub("-[0-9A-Z]+$","",dat.mat.a$sample_id)%in%
                                             participant.tables$submitter_id[
                                               participant.tables$gender%in%c("female")]]
                       ,c("Xip","Xiq")]
x.bool.gain<-(round(combine.x)<round(auto.medians-auto.hap.stdev))
x.bool.dt<-as.data.table(x.bool.gain)
x.bool.dt$cohort<-dat.mat.X$cohort[dat.mat.X$sample_id%in%
                                     dat.mat.a$sample_id[gsub("-[0-9A-Z]+$","",dat.mat.a$sample_id)%in%
                                                           participant.tables$submitter_id[
                                                             participant.tables$gender%in%c("female")]]]
x.bool.dt$X<-x.bool.dt$Xip|x.bool.dt$Xiq
x.bool.dt$sex<-"female"

gain.mat.x<-x.bool.dt[,lapply(.SD,sum,na.rm=TRUE),by=c("cohort","sex"),
                      .SDcols=colnames(x.bool.dt)[
                        !colnames(x.bool.dt)%in%c("cohort","sex")]]

female.dat<-dat.mat.X[dat.mat.X$sample_id%in%
                                 dat.mat.a$sample_id[gsub("-[0-9A-Z]+$","",dat.mat.a$sample_id)%in%
                                                       participant.tables$submitter_id[
                                                         participant.tables$gender%in%c("female")]],]
female.count<-as.data.table(female.dat)[,.N,by=c("cohort")]

gain.mat.x<-merge(gain.mat.x,female.count,by=c("cohort"))

gain.prop.x<-gain.mat.x[,.SD/N,by=c("cohort","sex"),.SDcols=colnames(x.bool.dt)[
  !colnames(x.bool.dt)%in%c("cohort","N","sex")]]

gain.prop.x.tot<-merge(gain.prop.x,total.count,by=c("cohort"))
# x.median.dt<-data.table(cohort=gain.prop.x.tot$cohort,
#                         median=gain.prop.x.tot$X,
#                         sex=gain.prop.x.tot$sex,
#                         group="X",
#                         total_count=gain.prop.x.tot$N)

x.median.dt<-tidyr::pivot_longer(gain.prop.x.tot[,!colnames(gain.prop.x.tot)%in%
                                                   c("X"),with=FALSE],
                                 cols=all_of(c("Xip","Xiq")),
                                 values_to="median",names_to="group")

gain.prop.auto.tot<-merge(gain.prop.auto,total.count,by=c("cohort"))
# auto.median.dt<-data.table(cohort=gain.prop.auto.tot$cohort,
#                            median=matrixStats::rowMedians(data.matrix(gain.prop.auto.tot[,
#                                                                                          3:(ncol(gain.prop.auto.tot)-1)]),
#                                                           na.rm=TRUE),
#                            sex=gain.prop.auto.tot$sex,
#                            group="autosome",
#                            total_count=gain.prop.x.tot$N)

auto.median.dt<-tidyr::pivot_longer(gain.prop.auto,cols=all_of(autosome.order),
                                    values_to="proportion")

auto.median.gc<-merge(auto.median.dt,gene.counts[,c("Arm","# Genes")],by.x=c("name"),
                      by.y="Arm")

reg.dt<-data.table()

n.genes.x<-arm.xa[!duplicated(arm.xa[,c("Arm","# Genes")])&
                    grepl("X",arm.xa$Arm)]
for(chrt in unique(auto.median.gc$cohort)){
  tmp.dat<-auto.median.gc[auto.median.gc$cohort%in%c(chrt),]
  reg.out<-lm(proportion~`# Genes`,data=tmp.dat)
  
  tmp.reg.dt<-data.table(cohort=chrt,coef=as.numeric(reg.out$coefficients[2]),
                         intercept=as.numeric(reg.out$coefficients[1]))
  
  tmp.x.res<-data.table(cohort=chrt,group=n.genes.x$Arm,
                        median=tmp.reg.dt$intercept+tmp.reg.dt$coef*n.genes.x$`# Genes`,
                        sex="autosome",
                        total_count=total.count$N[total.count$cohort%in%c(chrt)])
  reg.dt<-rbind(reg.dt,tmp.x.res)
}

reg.dt$group[reg.dt$group%in%c("Xp")]<-"Xip expected"
reg.dt$group[reg.dt$group%in%c("Xq")]<-"Xiq expected"

## statistically test enrichment

colnames(x.median.dt)[colnames(x.median.dt)%in%c("N")]<-"total_count"
plot.dt<-rbind(x.median.dt,reg.dt)

stat.dt<-data.table()
for(chrt in unique(plot.dt$cohort[!plot.dt$cohort%in%c("PRAD","TGCT")])){
  for(grp in c("Xip","Xiq")){
    xa.sub<-gain.mat.x[gain.mat.x$cohort%in%c(chrt),]
    
    xa.tmp<-data.table(value=sum(xa.sub[[grp]]),
                       N=unique(xa.sub$N))
    
    # auto.sub<-plot.dt[plot.dt$cohort%in%c(chrt)&
    #                     plot.dt$group%in%c("autosome")]
    
    auto.sub<-plot.dt[plot.dt$cohort%in%c(chrt)&
                        plot.dt$group%in%c(paste0(grp," expected")),]
    
    auto.tmp<-data.table(value=sum(auto.sub$median))
    
    binom.out<-binom.test(xa.tmp$value,xa.tmp$N,auto.tmp$value)$p.value
    effect.size<-log2(xa.tmp$value/xa.tmp$N)-log2(auto.tmp)
    
    tmp.out<-data.table(cohort=chrt,group=grp,pval=binom.out,effectsize=unlist(effect.size))
    stat.dt<-rbind(stat.dt,tmp.out)
  }
}

stat.dt$padj<-p.adjust(stat.dt$pval,method="fdr")
c25 <- c("grey",
         "#d62728" 
)

plot.dt$cohort_label<-paste0(plot.dt$cohort,"\nN=",
                             plot.dt$total_count)

plot.dt<-as.data.table(plot.dt)
plot.dt[,"total_val":=sum(median),by=c("cohort","group")]

plot.dt$cohort_label_factor<-factor(plot.dt$cohort_label,
                                    levels=unique(plot.dt$cohort_label[order(
                                      pmax(plot.dt$total_val[plot.dt$group%in%c("Xip","Xiq")],
                                           na.rm=TRUE),
                                      decreasing=TRUE)]))

plot.dt<-plot.dt[!plot.dt$cohort%in%c("PRAD","TGCT"),]

# plot.dt$cohort_label_factor<-factor(plot.dt$cohort_label,
#                                     levels=c("KICH\nN=84","OV\nN=260","DLBC\nN=42",
#                                              "MESO\nN=70","KIRP\nN=200","UCS\nN=47",
#                                              "ESCA\nN=79","LUSC\nN=302","UVM\nN=67",
#                                              "KIRP\nN=200","SKCM\nN=390","BRCA\nN=704",
#                                              "UCEC\nN=400","OV\nN=260","PRAD\nN=369",
#                                              "ACC\nN=64","GBM\nN=324","ESCA\nN=79",
#                                              "STAD\nN=409","UCS\nN=47","BLCA\nN=396",
#                                              "KIRC\nN=85","PAAD\nN=165","LUSC\nN=302",
#                                              "MESO\nN=70","KICH\nN=84","LGG\nN=411",
#                                              "THCA\nN=313","PCPG\nN=159","CHOL\nN=40",
#                                              "UVM\nN=67"))

plot.dt$cohort_label_factor<-factor(plot.dt$cohort_label,
                                    levels=unique(plot.dt$cohort_label_factor[order(-plot.dt$median)]))

plot.dt.sig<-plot.dt[plot.dt$cohort%in%stat.dt$cohort[stat.dt$padj<0.1],]

plot.dt.total<-plot.dt.sig[,sum(median),by=c("cohort","group")]

plot.dt.max<-plot.dt.total[,max(V1),by=c("cohort")]

plot.dt.sig.xap<-plot.dt.sig[plot.dt.sig$group%in%c("Xip"),]
plot.dt.sig.xaq<-plot.dt.sig[plot.dt.sig$group%in%c("Xiq"),]

plot.dt$chr_facet<-gsub(" expected","",plot.dt$group)
plot.dt$exp_group<-"observed"
plot.dt$exp_group[grep("expected",plot.dt$group)]<-"expected"

ggplot(plot.dt[plot.dt$cohort%in%
                 stat.dt$cohort[stat.dt$padj<0.1&
                                  stat.dt$effectsize>0],], aes(fill=sex, 
                                                               y=median, 
                                                               x=exp_group)) + 
  geom_bar(position="stack", stat="identity") +
  theme_classic()+
  #facet_wrap(~ cohort) +
  #facet_wrap(~cohort_label_factor+chr_facet,nrow=2)+
  ggh4x::facet_nested_wrap(~cohort_label_factor+chr_facet,nrow=3,
  )+
  scale_fill_manual("sex",
                    values=c25)+
  # scale_fill_manual("Xa:Xi ratio",
  #                   breaks = c("1:1","1:0","1:2",
  #                              "2:0","2:1","2:2","3:1","4:0"),
  #                   values = c("#1F77B4", "#FF7F0E","#8c564b","#17becf",
  #                              "#f7b6d2","#bcbd22","#7f7f7f","#9edae5"))+
  theme(axis.text.x=element_text(size=6,color="black",
                                 angle=30,hjust=1
  ),
  axis.text.y=element_text(size=6,color="black"),
  axis.title=element_text(size=6,color="black"),
  legend.text=element_text(size=6),
  legend.title=element_text(size=6),
  strip.text=element_text(size=6,
                          margin = margin(t = 0, r = 0, b = 0, l = 0, unit = "lines")),
  #strip.background = element_blank(),
  strip.placement = "outside",
  strip.background = element_rect(fill = NA, color = "white"),
  panel.spacing.y = unit(.01,"cm"),
  #panel.spacing.x = unit(c(0,2),"cm"),
  legend.key.size = unit(0.5, "cm")
  )+
  scale_y_continuous(expand = expansion(mult = c(0, 0.2)))+
  ylab('Proportion of tumors with loss')+
  xlab('Cohort')
ggsave("/czlab/mleventh/TCGA_phase/prop_xi_loss_all_auto_gain_regression_loss_only.pdf",
       width=10.37500,height=3.84375)
ggsave("/czlab/mleventh/TCGA_phase/prop_xi_loss_all_auto_gain_regression_loss_only.png",
       width=10.37500,height=3.84375)
