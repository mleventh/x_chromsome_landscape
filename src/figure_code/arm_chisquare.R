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

hypergeom_test<-function(x,m,n,k){
  # x: number of successes
  # m: number of successes in population
  # n: size of population
  # k: number of draws
  return(1-phyper(x-1,m,n-m,k))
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
## test gene density
# gencode<-fread("/czdata/References/GRCh38/gencode/gencode.v25.annotation.gtf")
# 
# colnames(gencode)[c(1,4,5)]<-c("chr","start","end")
# gencode$gene_name<-gsub(
#   'gene_name \\\"|\\"',"",
#   stringr::str_extract(gencode$V9,
#                        'gene_name \\"[0-9A-Za-z-\\.]+'))
# #gencode$chr<-gsub("chr","",gencode$chr)
# 
# gencode.exon<-gencode[gencode$V3%in%c("gene"),]
# gencode.exon$gene_length<-abs(gencode.exon$end-gencode.exon$start)
# 
# chr.sizes<-fread("/czdata/References/GRCh38/ChrArms.txt")
# chr.sub<-chr.sizes[grep("q",chr.sizes$label),]
# chr.sub$chr<-gsub("q","",chr.sub$label)
# 
# chr.lens<-data.table(chr=chr.sub$chr,
#                      len=chr.sub$right)
# mb.bins<-data.table()
# 
# for(chrom in unique(chr.lens$chr)){
#   tmp.dt<-data.table(chr=chrom,start=seq(0,chr.lens$len[
#     chr.lens$chr%in%c(chrom)]-1e6,by=1e6),end=seq(1e6,chr.lens$len[
#       chr.lens$chr%in%c(chrom)],by=1e6))
#   
#   mb.bins<-rbind(mb.bins,tmp.dt)
# }
# 
# gencode.mb<-determine_anchor_overlap(gencode.exon,mb.bins)
# 
# mb.bins$count<-0
# for(idx in unique(gencode.mb$rep2_idx)){
#   mb.bins$count[idx]<-nrow(gencode.mb[gencode.mb$rep2_idx%in%c(idx),])
# }
# 
# gene.count.per.mb<-mb.bins[,median(count,na.rm=TRUE),
#                            by=c("chr")]
# #gen.dens<-gencode.exon.len[,sum(gene_length)/len,by=c("chr")]
# gen.dens.len<-merge(gene.count.per.mb,chr.lens,by=c("chr"))
# gen.dens.len$len_mb<-gen.dens.len$len/1e6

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

y.arms<-data.table()
for(cohort in cohort.list){
  if(file.exists(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/recover/",
                        cohort,"/median_CNY_by_sample_chr_arm_norm.txt"))){
    y.tmp<-fread(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/recover/",
                             cohort,"/median_CNY_by_sample_chr_arm_norm.txt"))
    y.tmp$chr_arm<-gsub("chr","",y.tmp$chr_arm)
    y.tmp$cohort<-cohort
    y.arms<-rbind(y.arms,y.tmp)
  }
}
#y.arms<-fread("/czlab/mleventh/TCGA_phase/X_chrom_deseq/median_CNY_by_sample_chr_arm_norm.txt")

# y.arms<-merge(y.arms,ov.pur.ploid[,c("tumor_submitter_id","cohort")],
#               by.x="sample_id",by.y="tumor_submitter_id")

par.arms<-fread("/czlab/mleventh/TCGA_phase/X_chrom_deseq/median_PAR_by_sample_chr_arm.txt")
par.arms<-merge(par.arms,ov.pur.ploid[,c("tumor_submitter_id","cohort")],
                by.x="sample_id",by.y="tumor_submitter_id")

par.brca<-fread("/czlab/mleventh/TCGA_phase/X_chrom_deseq/median_PAR_by_sample_chr_arm_male_BRCA.txt")
par.brca<-merge(par.brca,ov.pur.ploid[,c("tumor_submitter_id","cohort")],
                by.x="sample_id",by.y="tumor_submitter_id")

par.arms<-rbind(par.arms[!par.arms$cohort%in%c("BRCA"),],
                par.brca[par.brca$cohort%in%c("BRCA"),])

arm.dist.nocent<-rbind(arm.dist.nocent,y.arms,par.arms
)

# par.arms<-fread("/czlab/mleventh/TCGA_phase/X_chrom_deseq/median_PAR_by_sample_chr_arm_female.txt")
# par.arms<-merge(par.arms,ov.pur.ploid[,c("tumor_submitter_id","cohort")],
#                 by.x="sample_id",by.y="tumor_submitter_id")
# 
# arm.dist.nocent<-rbind(arm.dist.nocent,par.arms)

dat.mat.a<-tidyr::pivot_wider(arm.dist.nocent[
  arm.dist.nocent$haplotype%in%c("A")&
    !grepl("X|Y",arm.dist.nocent$chr_arm)],
  names_from = chr_arm,values_from = haplotype_mean)

dat.mat.b<-tidyr::pivot_wider(arm.dist.nocent[
  arm.dist.nocent$haplotype%in%c("B")&
    !grepl("X|Y",arm.dist.nocent$chr_arm)],
  names_from = chr_arm, values_from = haplotype_mean)

min.mat<-pmin(data.matrix(dat.mat.a[,4:(ncol(dat.mat.a))]),
              data.matrix(dat.mat.b[,4:(ncol(dat.mat.a))]))
max.mat<-pmax(data.matrix(dat.mat.a[,4:(ncol(dat.mat.a))]),
              data.matrix(dat.mat.b[,4:(ncol(dat.mat.a))]))

dat.mat.a[,4:(ncol(dat.mat.a))]<-max.mat
dat.mat.b[,4:(ncol(dat.mat.b))]<-min.mat

dat.mat.X<-tidyr::pivot_wider(arm.dist.nocent[
  arm.dist.nocent$haplotype%in%c("A")&
    grepl("X",arm.dist.nocent$chr_arm)],
  names_from = chr_arm, values_from = haplotype_mean)

dat.mat.y<-tidyr::pivot_wider(arm.dist.nocent[
  arm.dist.nocent$haplotype%in%c("A")&
    grepl("Y",arm.dist.nocent$chr_arm)],
  names_from = chr_arm, values_from = haplotype_mean)

dat.mat.a<-dat.mat.a[dat.mat.a$sample_id%in%dat.mat.X$sample_id,]
dat.mat.b<-dat.mat.b[dat.mat.b$sample_id%in%dat.mat.X$sample_id,]
dat.mat.y<-dat.mat.y[dat.mat.y$sample_id%in%dat.mat.X$sample_id,]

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
                  "20p","20q","21q","22q","PAR1","PAR2"
)
combine.auto<-dat.mat.a[,
                        4:(ncol(dat.mat.a))]+dat.mat.b[dat.mat.b$sample_id%in%
                                                         dat.mat.a$sample_id,4:(ncol(dat.mat.b))]
auto.bool.gain<-(round(combine.auto)>round((auto.medians.combine+auto.stdev)))|(round(combine.auto)<round((auto.medians.combine-auto.stdev)))
auto.bool.dt<-as.data.table(auto.bool.gain)
#auto.bool.dt$autosome<-apply(auto.bool.dt,1,any)
auto.bool.dt$cohort<-dat.mat.a$cohort
auto.bool.dt$sex<-sex.rows
auto.bool.dt$sample_id<-dat.mat.a$sample_id

gain.mat.auto<-auto.bool.dt[,lapply(.SD,sum,na.rm=TRUE),by=c("cohort","sex"),
                            .SDcols=colnames(auto.bool.dt)[
                              !colnames(auto.bool.dt)%in%c("cohort","sex","sample_id")]]
# gain.mat.auto<-auto.bool.dt[,lapply(.SD,sum,na.rm=TRUE),by=c("cohort","sex"),
#                             .SDcols=c("autosome")]
gain.mat.auto<-merge(gain.mat.auto,total.count,by=c("cohort"))

gain.prop.auto<-gain.mat.auto[,.SD/N,by=c("cohort","sex"),.SDcols=colnames(auto.bool.dt)[
  !colnames(auto.bool.dt)%in%c("cohort","N","sex","sample_id")]]

#gain.prop.auto<-gain.mat.auto[,.SD/N,by=c("cohort","sex"),.SDcols=c("autosome")]

combine.x<-dat.mat.X[dat.mat.X$sample_id%in%
                       dat.mat.a$sample_id,c("Xap","Xaq")]
x.bool.gain<-(round(combine.x)>round(auto.medians+auto.hap.stdev))
x.bool.dt<-as.data.table(x.bool.gain)
x.bool.dt$cohort<-dat.mat.a$cohort
x.bool.dt$X<-x.bool.dt$Xap|x.bool.dt$Xaq
x.bool.dt$sex<-sex.rows
x.bool.dt$sample_id<-dat.mat.X$sample_id

combine.xi<-dat.mat.X[dat.mat.X$sample_id%in%
                       dat.mat.a$sample_id[sex.rows=="female"],c("Xip","Xiq")]
x.bool.loss<-(round(combine.xi)<round(auto.medians-auto.hap.stdev))
xi.bool.dt<-as.data.table(x.bool.loss)
xi.bool.dt$cohort<-dat.mat.X$cohort[dat.mat.X$sample_id%in%
                               dat.mat.a$sample_id[sex.rows=="female"]]
xi.bool.dt$X<-xi.bool.dt$Xip|xi.bool.dt$Xiq
xi.bool.dt$sex<-"female"
xi.bool.dt$sample_id<-dat.mat.X$sample_id[dat.mat.X$sample_id%in%
                                        dat.mat.a$sample_id[sex.rows=="female"]]

combine.y<-dat.mat.y[dat.mat.y$sample_id%in%
                       dat.mat.a$sample_id,c("Yp","Yq")]
male.med<-auto.medians[auto.bool.dt$sample_id%in%dat.mat.y$sample_id]
male.stdev<-auto.hap.stdev[auto.bool.dt$sample_id%in%dat.mat.y$sample_id]
y.bool.loss<-(round(combine.y)<round(auto.medians-auto.hap.stdev))
y.bool.dt<-as.data.table(y.bool.loss)
y.bool.dt$cohort<-dat.mat.y$cohort[dat.mat.y$sample_id%in%
                                     dat.mat.a$sample_id]
y.bool.dt$Y<-y.bool.dt$Yp|y.bool.dt$Yq
y.bool.dt$sex<-"male"
y.bool.dt$sample_id<-dat.mat.y$sample_id

## per-cohort, test diff
x.chroms<-c("Xap","Xaq")
combine.bool.dt<-merge(auto.bool.dt[,c("sample_id","cohort",autosome.order),
                                    with=FALSE],
                       x.bool.dt[,c("sample_id","cohort",x.chroms),
                                 with=FALSE],by=c("sample_id","cohort"))

combine.bool.dt<-merge(combine.bool.dt,y.bool.dt[,c("sample_id","Yp","Yq")],
                       by=c("sample_id"),all.x=TRUE)

combine.bool.dt<-merge(combine.bool.dt,xi.bool.dt[,c("sample_id","Xip","Xiq")],
                       by=c("sample_id"),all.x=TRUE)

combine.bool.dt[is.na(combine.bool.dt)]<-FALSE

# chisq.stat.table<-data.table()
# for(chrt in c("CRC")){
#   for(x.chrom in c(autosome.order,x.chroms)){
#     #test.x<-x.bool.dt[x.bool.dt$cohort%in%c(chrt),x.chrom,with=FALSE]
#     test.x<-combine.bool.dt[combine.bool.dt$cohort%in%c(chrt),x.chrom,with=FALSE]
#     for(auto in c(autosome.order,x.chroms)){
#       test.auto<-combine.bool.dt[combine.bool.dt$cohort%in%c(chrt),auto,with=FALSE]
#       
#       test.table<-table(test.x[[1]],test.auto[[1]])
#       chisq.out<-chisq.test(test.table)
#       
#       tmp.table<-data.table(chrt=chrt,p_val=chisq.out$p.value,
#                             x_true=sum(test.x[[1]]),x_false=nrow(test.x)-sum(test.x[[1]]),
#                             auto_true=sum(test.auto[[1]]),auto_false=nrow(test.auto)-sum(test.auto[[1]]),
#                             x_chrom=x.chrom,
#                             intersect_size=sum(test.x[[1]]&test.auto[[1]]),
#                             xor_x=sum(!(test.x[[1]]&test.auto[[1]])&(test.x[[1]])),
#                             xor_auto=sum(!(test.x[[1]]&test.auto[[1]])&(test.auto[[1]])),
#                             autosome=auto)
#       chisq.stat.table<-rbind(chisq.stat.table,tmp.table)
#     }
#   }
# }
# 
# chisq.stat.table[,"padj":=p.adjust(p_val),by=c("chrt","x_chrom")]
# 
# write.table(chisq.stat.table,"/czlab/mleventh/TCGA_phase/X_chrom_deseq/aneuploidy_test_2_by_2.txt",
#             sep='\t',quote=F,row.names=F)

chisq.stat.table<-data.table()
for(chrt in unique(combine.bool.dt$cohort)){
  for(x.chrom in c(autosome.order,x.chroms,"Xiq","Xip","Yp","Yq")){
    #test.x<-x.bool.dt[x.bool.dt$cohort%in%c(chrt),x.chrom,with=FALSE]
    # if(x.chrom%in%c("Yp","Yq")){
    #   test.x<-combine.bool.dt[combine.bool.dt$cohort%in%c(chrt)&
    #                             combine.bool.dt$sample_id%in%dat.mat.y$sample_id,
    #                           x.chrom,with=FALSE]
    # }else if(x.chrom%in%c("Xip","Xiq")){
    #   test.x<-combine.bool.dt[combine.bool.dt$cohort%in%c(chrt)&
    #                             combine.bool.dt$sample_id%in%xi.bool.dt$sample_id,
    #                           x.chrom,with=FALSE]
    # }else{
    #   test.x<-combine.bool.dt[combine.bool.dt$cohort%in%c(chrt),x.chrom,with=FALSE]
    # }
    for(auto in c(autosome.order,x.chroms,"Xiq","Xip","Yp","Yq")){
      
      if((x.chrom%in%c("Yp","Yq")|auto%in%c("Yp","Yq"))&!(
        (x.chrom%in%c("Yp","Yq")&auto%in%c("Xip","Xiq"))|
        (auto%in%c("Yp","Yq")&x.chrom%in%c("Xip","Xiq")))){
        test.auto<-combine.bool.dt[combine.bool.dt$cohort%in%c(chrt)&
                                  combine.bool.dt$sample_id%in%dat.mat.y$sample_id,
                                auto,with=FALSE]
        test.x<-combine.bool.dt[combine.bool.dt$cohort%in%c(chrt)&
                                  combine.bool.dt$sample_id%in%dat.mat.y$sample_id,
                                x.chrom,with=FALSE]
      }else if((x.chrom%in%c("Xip","Xiq")|auto%in%c("Xip","Xiq"))&!(
        (x.chrom%in%c("Xip","Xiq")&auto%in%c("Yp","Yq"))|
        (auto%in%c("Xip","Xiq")&x.chrom%in%c("Yp","Yq")))){
        test.auto<-combine.bool.dt[combine.bool.dt$cohort%in%c(chrt)&
                                  combine.bool.dt$sample_id%in%xi.bool.dt$sample_id,
                                auto,with=FALSE]
        test.x<-combine.bool.dt[combine.bool.dt$cohort%in%c(chrt)&
                                     combine.bool.dt$sample_id%in%xi.bool.dt$sample_id,
                                   x.chrom,with=FALSE]
      }else if(!x.chrom%in%c("Xip","Xiq","Yp","Yq")&
               !auto%in%c("Xip","Xiq","Yp","Yq")){
        test.auto<-combine.bool.dt[combine.bool.dt$cohort%in%c(chrt),auto,with=FALSE]
        test.x<-combine.bool.dt[combine.bool.dt$cohort%in%c(chrt),x.chrom,with=FALSE]
      }else if((x.chrom%in%c("Xip","Xiq")&auto%in%c("Yp","Yq"))|
                (x.chrom%in%c("Yp","Yq")&auto%in%c("Xip","Xiq"))){
        test.auto<-data.table(x=c(FALSE))
        test.x<-data.table(x=c(FALSE))
      }
      # test.table<-table(test.x[[1]],test.auto[[1]])
      # chisq.out<-chisq.test(test.table)

      hypergeom_p<-hypergeom_test(sum(test.x&test.auto),sum(test.x),nrow(test.x),
                                  sum(test.auto))
      
      tmp.table<-data.table(chrt=chrt,p_val=hypergeom_p,
                            x_true=sum(test.x[[1]]),x_false=nrow(test.x)-sum(test.x[[1]]),
                            auto_true=sum(test.auto[[1]]),auto_false=nrow(test.auto)-sum(test.auto[[1]]),
                            x_chrom=x.chrom,
                            intersect_size=sum(test.x[[1]]&test.auto[[1]]),
                            xor_x=sum(!(test.x[[1]]&test.auto[[1]])&(test.x[[1]])),
                            xor_auto=sum(!(test.x[[1]]&test.auto[[1]])&(test.auto[[1]])),
                            autosome=auto)
      chisq.stat.table<-rbind(chisq.stat.table,tmp.table)
    }
  }
}

chisq.stat.table[,"padj":=p.adjust(p_val),by=c("chrt","x_chrom")]
chisq.stat.table$intersect_perc<-chisq.stat.table$intersect_size/chisq.stat.table$auto_true

write.table(chisq.stat.table,"/czlab/mleventh/TCGA_phase/X_chrom_deseq/recover/aneuploidy_test_hypergeom_all_Y_Xi.txt",
            sep='\t',quote=F,row.names=F)

for(sub.coh in unique(chisq.stat.table$chrt[which(chisq.stat.table$padj<0.1&grepl("X",
                    chisq.stat.table$x_chrom)&!grepl("X",
                                              chisq.stat.table$autosome))])){
  print(sub.coh)
  qval.mat<-tidyr::pivot_wider(chisq.stat.table[chisq.stat.table$chrt%in%c(sub.coh),
                                                c("x_chrom","autosome","padj")],
    names_from = x_chrom,values_from = padj)
  qval.mat.plot<-data.matrix(qval.mat[,2:ncol(qval.mat)])
  qval.mat.plot[is.na(qval.mat.plot)]<-1
  ast.mat<-ifelse(qval.mat.plot<0.1,"*","")
  
  prop.mat<-tidyr::pivot_wider(chisq.stat.table[chisq.stat.table$chrt%in%c(sub.coh),c("x_chrom","autosome","intersect_perc")],
                               names_from = x_chrom,values_from = intersect_perc)
  
  prop.mat.plot<-data.matrix(prop.mat[,2:ncol(prop.mat)])
  rownames(prop.mat.plot)<-prop.mat$autosome
  rownames(qval.mat.plot)<-prop.mat$autosome
  
  breaks<-c(seq(0,1,
                length.out=52))
  
  # col_fun = colorRamp2(c(seq(0,1,
  #                            length.out=52)),
  #                      colorRampPalette(c("white","red"))(52))
  
  col_fun = circlize::colorRamp2(c(seq(1,0.1,length.out=1),
                                   seq(0.1,min(qval.mat.plot),length.out=49)),
                                 colorRampPalette(c("white","red"))(50))
  
  pdf(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/plots/recover/arm_overlaps_",sub.coh,
             "_hypergeom_x_gain.pdf"),
      width=10.8125,height=3.9375)
  
  p1<-Heatmap(qval.mat.plot,
          name="FDR-adjusted\np-value",
          cell_fun = function(j, i, x, y, w, h, col) { # add text to each grid
            grid.text(paste0(round(qval.mat.plot[i, j],2)), x, y,
            gp = gpar(fontsize = 6))
          },
          heatmap_legend_param = list(labels_gp = gpar(fontsize = 6),
                                      title_gp = gpar(fontsize = 6, fontface = "bold")),
          row_names_gp = gpar(fontsize = 6),
          column_names_gp = gpar(fontsize = 6),
          column_names_centered = TRUE,
          #breaks=breaks,
          #color=cols,
          col=col_fun,
          show_row_names = TRUE,
          show_column_names=TRUE,
          column_names_rot = 0,
          cluster_rows = FALSE,
          cluster_columns = FALSE)
  draw(p1)
  dev.off()
}

breaks<-c(seq(-1,0,length.out=ceiling(51/2)+1),
          seq(0,1,
              length.out=floor(51/2)))

col_fun = colorRamp2(c(seq(-1,0,length.out=ceiling(51/2)+1),
                       seq(0,1,
                           length.out=floor(51/2))),
                     colorRampPalette(c("blue","white","red"))(52))
auto.bool.gain<-(round(combine.auto)>round((auto.medians.combine+auto.stdev)))
auto.gain.dt<-as.data.table(auto.bool.gain)
auto.gain.dt<-auto.gain.dt*1
auto.gain.dt[is.na(auto.gain.dt)]<-0

auto.bool.loss<-(round(combine.auto)<round((auto.medians.combine-auto.stdev)))
auto.loss.dt<-as.data.table(auto.bool.loss)
auto.loss.dt<-ifelse(as.matrix(auto.loss.dt),-1,0)
auto.loss.dt[is.na(auto.loss.dt)]<-0

auto.bool.dt<-auto.gain.dt+auto.loss.dt

auto.bool.dt$sample_id<-dat.mat.a$sample_id
auto.bool.dt$cohort<-dat.mat.a$cohort
auto.bool.dt$sex<-sex.rows

combine.x<-dat.mat.X[dat.mat.X$sample_id%in%
                       dat.mat.a$sample_id,c("Xap","Xaq",
                                             "Xip","Xiq")]
x.bool.gain<-(round(combine.x)>round(auto.medians+auto.hap.stdev))
x.gain.dt<-as.data.table(x.bool.gain)
x.gain.dt<-x.gain.dt*1

x.bool.loss<-(round(combine.x)<round(auto.medians-auto.hap.stdev))
x.loss.dt<-as.data.table(x.bool.loss)
x.loss.dt[is.na(x.loss.dt)]<-0
x.loss.dt<-ifelse(as.matrix(x.loss.dt),-1,0)

x.bool.dt<-x.gain.dt+x.loss.dt
x.bool.dt$sample_id<-dat.mat.X$sample_id
x.bool.dt$cohort<-dat.mat.X$cohort

combine.y<-dat.mat.y[dat.mat.y$sample_id%in%
                       dat.mat.a$sample_id,c("Yp","Yq")]
y.bool.gain<-(round(combine.y)>round(auto.medians+auto.hap.stdev))
y.gain.dt<-as.data.table(y.bool.gain)
y.gain.dt<-y.gain.dt*1

y.bool.loss<-(round(combine.y)<round(auto.medians-auto.hap.stdev))
y.loss.dt<-as.data.table(y.bool.loss)
y.loss.dt<-ifelse(as.matrix(y.loss.dt),-1,0)

y.bool.dt<-y.gain.dt+y.loss.dt
y.bool.dt$sample_id<-dat.mat.y$sample_id

## make table for downstream classifications
merge.table<-merge(auto.bool.dt[,
                                 c("sample_id","cohort","sex",autosome.order),with=FALSE],
                    x.bool.dt[,
                              c("sample_id","Xap","Xaq",
                                "Xip","Xiq"),with=FALSE],by=c("sample_id"))
merge.table<-merge(merge.table,y.bool.dt[,c("sample_id",
                                             "Yp","Yq"),with=FALSE],
                   by=c("sample_id"),all.x=TRUE)
merge.table$aneuploidy_score<-rowSums(abs(merge.table[,autosome.order[
  1:(length(autosome.order)-2)],with=FALSE]))

write.table(merge.table,"/czlab/mleventh/TCGA_phase/X_chrom_deseq/recover/arm_aneu_scores_xaiy.txt",
            sep='\t',quote=F,row.names=F)

write.table(merge.table[,colnames(merge.table)%in%c("sample_id","cohort","sex",
                                                    "Xap","Xaq","Xip","Xiq"),with=FALSE],
            "/czlab/mleventh/TCGA_phase/X_chrom_deseq/recover/xa_xi_aneuploidy.txt",
            sep='\t',quote=F,row.names=F)

merge.in.mat<-merge(auto.bool.dt[auto.bool.dt$cohort%in%c("CRC"),
                                             c("sample_id",autosome.order),with=FALSE],
                                x.bool.dt[x.bool.dt$cohort%in%c("CRC"),
                                          c("sample_id","Xap","Xaq",
                                            "Xip","Xiq"),with=FALSE],by=c("sample_id"))

merge.in.mat<-data.matrix(merge(merge.in.mat,y.bool.dt[,c("sample_id",
                                              "Yp","Yq"),with=FALSE],
                    by=c("sample_id"),all.x=TRUE))
merge.in.mat[is.na(merge.in.mat)]<-0

arm.dist<-dist(merge.in.mat[,c("Xap","Xaq")])
armclust<-hclust(arm.dist)

pdf("taylordir/plots/CRC_arm_xa_cluster_binary_Xi_Y_PAR.pdf",
    width=3.666667,height=3.937500)
Heatmap(t(merge.in.mat[,!colnames(merge.in.mat)%in%c("sample_id")]),
        name="Copy number status",
        #cluster_rows = armclust,
        cluster_columns = FALSE,
        heatmap_legend_param = list(labels_gp = gpar(fontsize = 6),
                                    title_gp = gpar(fontsize = 6, fontface = "bold")),
        row_names_gp = gpar(fontsize = 6),
        column_names_gp = gpar(fontsize = 6),
        column_names_centered = TRUE,
        #breaks=breaks,
        #color=cols,
        col=col_fun,
        show_row_names = TRUE,
        show_column_names=TRUE,
        column_names_rot = 0,
        cluster_rows = FALSE,
        #cluster_columns = FALSE
        )
dev.off()

## do it alllllll....but first just X Y and PAR
merge.in.mat<-merge(auto.bool.dt[,
                                 c("sample_id","cohort",autosome.order),with=FALSE],
                    x.bool.dt[,
                              c("sample_id","Xap","Xaq",
                                "Xip","Xiq"),with=FALSE],by=c("sample_id"))

merge.in.mat<-merge(merge.in.mat,y.bool.dt[,c("sample_id",
                                                             "Yp","Yq"),with=FALSE],
                                   by=c("sample_id"),all.x=TRUE)

merge.in.mat<-merge.in.mat[order(merge.in.mat$cohort,-merge.in.mat[["Xap"]],
                                 -merge.in.mat[["Xaq"]],-merge.in.mat[["Xip"]],
                                 -merge.in.mat[["Xiq"]],-merge.in.mat[["Yp"]],
                                 -merge.in.mat[["Yq"]]),]

tcga.colors<-fread("/czdata/mleventh/ref/TCGA_hex.tsv")
tcga.colors$`Study Abbreviation`[tcga.colors$`Study Abbreviation`%in%c("COAD")]<-"CRC"

color.vec<-c()
for(i in 1:nrow(merge.in.mat)){
  color.vec<-c(color.vec,tcga.colors$`Hex Colors`[tcga.colors$`Study Abbreviation`%in%
                                                    merge.in.mat$cohort[i]])
  names(color.vec)[i]<-merge.in.mat$cohort[i]
}

anno.df<-data.frame(Tumor = merge.in.mat$cohort)
anno_col_fun = list(Tumor = color.vec)

row_ha <- HeatmapAnnotation(df=anno.df,
                              col = anno_col_fun,which="column",
                            annotation_name_gp=gpar(fontsize=6),
                            annotation_legend_param = list(
                              title_gp = gpar(fontsize = 6,
                                              fontface = "bold"), 
                              labels_gp = gpar(fontsize = 6),
                              ncol=6
                            ))

merge.in.matrix<-data.matrix(merge.in.mat)
#merge.in.mat[is.na(merge.in.mat)]<-0

plot.mat<-t(merge.in.matrix[,colnames(merge.in.matrix)%in%c("Xap","Xaq","Xip","Xiq","Yp","Yq")])
plot.mat.order<-plot.mat[c("Xap","Xaq","Xip","Xiq","Yp","Yq"),]

pdf("taylordir/plots/all_tumor_xy_heatmap_small_recover.pdf",
    width=5.9,height=1)
p1<-Heatmap(plot.mat.order,
        name="Copy\nnumber",
        #cluster_rows = armclust,
        cluster_columns = FALSE,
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
        show_column_names=TRUE,
        column_names_rot = 0,
        cluster_rows = FALSE,
        use_raster=TRUE,raster_quality=5
        #cluster_columns = FALSE
)

draw(p1, annotation_legend_side = "right")
dev.off()

## do it with the combined second sex chromosome
new.mat<-rbind(rowSums(cbind(plot.mat["Xip",],plot.mat["Yp",]),na.rm=TRUE),
               rowSums(cbind(plot.mat["Xiq",],plot.mat["Yq",]),na.rm=TRUE))
rownames(new.mat)<-c("Xip/Yp","Xiq/Yq")

new.mat[new.mat>1]<-1
new.mat[new.mat<(-1)]<-(-1)
plot.mat.order<-rbind(plot.mat[c("Xap","Xaq"),],new.mat[c("Xip/Yp","Xiq/Yq"),])

pdf("taylordir/plots/all_tumor_xy_heatmap_small_second_sexcombine.pdf",
    width=5.9,height=1)
p1<-Heatmap(plot.mat.order,
            name="Copy\nnumber",
            #cluster_rows = armclust,
            cluster_columns = FALSE,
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
            show_column_names=TRUE,
            column_names_rot = 0,
            cluster_rows = FALSE,
            use_raster=TRUE,raster_quality=5
            #cluster_columns = FALSE
)

draw(p1, annotation_legend_side = "right")
dev.off()

## all right now the whole darn thing
merge.table<-fread("/czlab/mleventh/TCGA_phase/X_chrom_deseq/recover/arm_aneu_scores_xaiy.txt")

## hierarchically cluster within cohorts based on autosomes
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
for(chrt in unique(merge.table$cohort)[order(unique(merge.table$cohort))]){
  tmp.table<-merge.table[merge.table$cohort%in%c(chrt),]
  tmp.order<-tmp.table[cl_results[[chrt]]$order,]
  
  plot.mat<-rbind(plot.mat,tmp.order)
}

plot.mat.order<-t(plot.mat[,!colnames(plot.mat)%in%c("sample_id","cohort","sex",
                                                     "aneuploidy_score","PAR1","PAR2"),
                           with=FALSE])

tcga.colors<-fread("/czdata/mleventh/ref/TCGA_hex.tsv")
tcga.colors$`Study Abbreviation`[tcga.colors$`Study Abbreviation`%in%c("COAD")]<-"CRC"

color.vec<-c()
for(i in 1:nrow(plot.mat)){
  color.vec<-c(color.vec,tcga.colors$`Hex Colors`[tcga.colors$`Study Abbreviation`%in%
                                                    plot.mat$cohort[i]])
  names(color.vec)[i]<-plot.mat$cohort[i]
}

anno.df<-data.frame(Tumor = plot.mat$cohort)
anno_col_fun = list(Tumor = color.vec)

row_ha <- HeatmapAnnotation(df=anno.df,
                            col = anno_col_fun,which="column",
                            annotation_name_gp=gpar(fontsize=6),
                            annotation_legend_param = list(
                              title_gp = gpar(fontsize = 6,
                                              fontface = "bold"), 
                              labels_gp = gpar(fontsize = 6),
                              ncol=6
                            ))
#plot.mat.order<-plot.mat[c("Xap","Xaq","Xip","Xiq","Yp","Yq"),]

pdf("taylordir/plots/all_tumor_all_chrom_heatmap_recover_hclust.pdf",
    width=8.28125,height=3.81250)
p1<-Heatmap(plot.mat.order,
            name="Copy number status",
            #cluster_rows = armclust,
            cluster_columns = FALSE,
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
            show_column_names=TRUE,
            column_names_rot = 0,
            cluster_rows = FALSE,
            use_raster=TRUE,raster_quality=5
            #cluster_columns = FALSE
)

draw(p1, annotation_legend_side = "right")
dev.off()

## repeat but annotate with sex
anno.df<-data.frame(Tumor = plot.mat$cohort,
                    Sex = plot.mat$sex)
anno_col_fun = list(Tumor = color.vec,
                    Sex = c("male" = "lightblue", "female" = "lightpink"))

row_ha <- HeatmapAnnotation(df=anno.df,
                            col = anno_col_fun,which="column",
                            annotation_name_gp=gpar(fontsize=6),
                            annotation_legend_param = list(
                              title_gp = gpar(fontsize = 6,
                                              fontface = "bold"), 
                              labels_gp = gpar(fontsize = 6),
                              ncol=6
                            ))

pdf("taylordir/plots/all_tumor_all_chrom_heatmap_recover_hclust_sex_anno.pdf",
    width=8.28125,height=4)
p1<-Heatmap(plot.mat.order,
            name="Copy number status",
            #cluster_rows = armclust,
            cluster_columns = FALSE,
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
            show_column_names=TRUE,
            column_names_rot = 0,
            cluster_rows = FALSE,
            use_raster=TRUE,raster_quality=5
            #cluster_columns = FALSE
)

draw(p1, annotation_legend_side = "right")
dev.off()

## all right now the whole darn thing, combining Xa and Xi
plot.mat<-t(merge.in.matrix[,!colnames(merge.in.matrix)%in%c("sample_id","cohort",
                                                             "PAR1","PAR2"
)])

new.mat<-rbind(rowSums(cbind(plot.mat["Xip",],plot.mat["Yp",]),na.rm=TRUE),
               rowSums(cbind(plot.mat["Xiq",],plot.mat["Yq",]),na.rm=TRUE))
rownames(new.mat)<-c("Xip/Yp","Xiq/Yq")

new.mat[new.mat>1]<-1
new.mat[new.mat<(-1)]<-(-1)
plot.mat.order<-rbind(plot.mat[!rownames(plot.mat)%in%c("Xip","Xiq",
                                                       "Yp","Yq"),],
                      new.mat[c("Xip/Yp","Xiq/Yq"),])

#plot.mat.order<-plot.mat.order[c("Xap","Xaq","Xip/Yp","Xiq/Yq"),]

pdf("taylordir/plots/all_tumor_all_chrom_heatmap_recover_second_sexcombine.pdf",
    width=8.28125,height=3.81250)
p1<-Heatmap(plot.mat.order,
            name="Copy number status",
            #cluster_rows = armclust,
            cluster_columns = FALSE,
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
            show_column_names=TRUE,
            column_names_rot = 0,
            cluster_rows = FALSE,
            use_raster=TRUE,raster_quality=5
            #cluster_columns = FALSE
)

draw(p1, annotation_legend_side = "right")
dev.off()

## repeat just X and Y
chisq.stat.table<-data.table()
for(chrt in unique(combine.bool.dt$cohort)){
  for(x.chrom in c(x.chroms,"Xiq","Xip","Yp","Yq")){
    #test.x<-x.bool.dt[x.bool.dt$cohort%in%c(chrt),x.chrom,with=FALSE]
    # if(x.chrom%in%c("Yp","Yq")){
    #   test.x<-combine.bool.dt[combine.bool.dt$cohort%in%c(chrt)&
    #                             combine.bool.dt$sample_id%in%dat.mat.y$sample_id,
    #                           x.chrom,with=FALSE]
    # }else if(x.chrom%in%c("Xip","Xiq")){
    #   test.x<-combine.bool.dt[combine.bool.dt$cohort%in%c(chrt)&
    #                             combine.bool.dt$sample_id%in%xi.bool.dt$sample_id,
    #                           x.chrom,with=FALSE]
    # }else{
    #   test.x<-combine.bool.dt[combine.bool.dt$cohort%in%c(chrt),x.chrom,with=FALSE]
    # }
    for(auto in c(x.chroms,"Xiq","Xip","Yp","Yq")){
      
      if((x.chrom%in%c("Yp","Yq")|auto%in%c("Yp","Yq"))&!(
        (x.chrom%in%c("Yp","Yq")&auto%in%c("Xip","Xiq"))|
        (auto%in%c("Yp","Yq")&x.chrom%in%c("Xip","Xiq")))){
        test.auto<-combine.bool.dt[combine.bool.dt$cohort%in%c(chrt)&
                                     combine.bool.dt$sample_id%in%dat.mat.y$sample_id,
                                   auto,with=FALSE]
        test.x<-combine.bool.dt[combine.bool.dt$cohort%in%c(chrt)&
                                  combine.bool.dt$sample_id%in%dat.mat.y$sample_id,
                                x.chrom,with=FALSE]
      }else if((x.chrom%in%c("Xip","Xiq")|auto%in%c("Xip","Xiq"))&!(
        (x.chrom%in%c("Xip","Xiq")&auto%in%c("Yp","Yq"))|
        (auto%in%c("Xip","Xiq")&x.chrom%in%c("Yp","Yq")))){
        test.auto<-combine.bool.dt[combine.bool.dt$cohort%in%c(chrt)&
                                     combine.bool.dt$sample_id%in%xi.bool.dt$sample_id,
                                   auto,with=FALSE]
        test.x<-combine.bool.dt[combine.bool.dt$cohort%in%c(chrt)&
                                  combine.bool.dt$sample_id%in%xi.bool.dt$sample_id,
                                x.chrom,with=FALSE]
      }else if(!x.chrom%in%c("Xip","Xiq","Yp","Yq")&
               !auto%in%c("Xip","Xiq","Yp","Yq")){
        test.auto<-combine.bool.dt[combine.bool.dt$cohort%in%c(chrt),auto,with=FALSE]
        test.x<-combine.bool.dt[combine.bool.dt$cohort%in%c(chrt),x.chrom,with=FALSE]
      }else if((x.chrom%in%c("Xip","Xiq")&auto%in%c("Yp","Yq"))|
               (x.chrom%in%c("Yp","Yq")&auto%in%c("Xip","Xiq"))){
        test.auto<-data.table(x=c(FALSE))
        test.x<-data.table(x=c(FALSE))
      }
      # test.table<-table(test.x[[1]],test.auto[[1]])
      # chisq.out<-chisq.test(test.table)
      
      hypergeom_p<-phyper(sum(test.x&test.auto),sum(test.x),nrow(test.x),
                                  sum(test.auto))
      
      tmp.table<-data.table(chrt=chrt,p_val=hypergeom_p,
                            x_true=sum(test.x[[1]]),x_false=nrow(test.x)-sum(test.x[[1]]),
                            auto_true=sum(test.auto[[1]]),auto_false=nrow(test.auto)-sum(test.auto[[1]]),
                            x_chrom=x.chrom,
                            intersect_size=sum(test.x[[1]]&test.auto[[1]]),
                            xor_x=sum(!(test.x[[1]]&test.auto[[1]])&(test.x[[1]])),
                            xor_auto=sum(!(test.x[[1]]&test.auto[[1]])&(test.auto[[1]])),
                            autosome=auto)
      chisq.stat.table<-rbind(chisq.stat.table,tmp.table)
    }
  }
}

chisq.stat.table[,"padj":=p.adjust(p_val),by=c("chrt","x_chrom")]
chisq.stat.table$intersect_perc<-chisq.stat.table$intersect_size/chisq.stat.table$auto_true

chisq.sub<-chisq.stat.table[!((grepl("Xa",chisq.stat.table$x_chrom)&grepl("Xa",chisq.stat.table$autosome))|
                                (grepl("Xi",chisq.stat.table$x_chrom)&grepl("Xi",chisq.stat.table$autosome))|
                                 (grepl("Y",chisq.stat.table$x_chrom)&grepl("Y",chisq.stat.table$autosome)))]
write.table(chisq.sub,"/czlab/mleventh/TCGA_phase/X_chrom_deseq/aneuploidy_test_hypergeom_XY_only.txt",
            sep='\t',quote=F,row.names=F)

chisq.sub$group<-paste0(gsub("p|q","",chisq.sub$x_chrom)," vs ",gsub("p|q","",
                                                                     chisq.sub$autosome))

qval.mat<-tidyr::pivot_wider(chisq.sub[,c("chrt","padj","group"),
                                       with=FALSE],names_from = chrt,                
                             values_from = padj,
                             values_fn = min)

breaks<-c(seq(0,1,
              length.out=52))

# col_fun = colorRamp2(c(seq(0,1,
#                            length.out=52)),
#                      colorRampPalette(c("white","red"))(52))
qval.mat.plot<-data.matrix(qval.mat[,2:ncol(qval.mat),with=FALSE])

rownames(qval.mat.plot)<-qval.mat$group
col_fun = circlize::colorRamp2(c(seq(1,0.1,length.out=1),
                                 seq(0.1,min(qval.mat.plot),length.out=49)),
                               colorRampPalette(c("white","red"))(50))

pdf(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/plots/Xa_vs_xi_vs_y_hypergeom_underrep.pdf"),
    width=7.010417,height=1.437500)


p1<-Heatmap(qval.mat.plot,
            name="FDR-adjusted\np-value",
            cell_fun = function(j, i, x, y, w, h, col) { # add text to each grid
              grid.text(paste0(round(qval.mat.plot[i, j],2)), x, y,
                        gp = gpar(fontsize = 6))
            },
            heatmap_legend_param = list(labels_gp = gpar(fontsize = 6),
                                        title_gp = gpar(fontsize = 6, fontface = "bold")),
            row_names_gp = gpar(fontsize = 6),
            column_names_gp = gpar(fontsize = 6),
            column_names_centered = TRUE,
            #breaks=breaks,
            #color=cols,
            col=col_fun,
            show_row_names = TRUE,
            show_column_names=TRUE,
            column_names_rot = 30,
            cluster_rows = FALSE,
            cluster_columns = FALSE)
draw(p1)
dev.off()

## and one more time for hypergeometric overrep
chisq.stat.table<-data.table()
for(chrt in unique(combine.bool.dt$cohort)){
  for(x.chrom in c(x.chroms,"Xiq","Xip","Yp","Yq")){
    #test.x<-x.bool.dt[x.bool.dt$cohort%in%c(chrt),x.chrom,with=FALSE]
    # if(x.chrom%in%c("Yp","Yq")){
    #   test.x<-combine.bool.dt[combine.bool.dt$cohort%in%c(chrt)&
    #                             combine.bool.dt$sample_id%in%dat.mat.y$sample_id,
    #                           x.chrom,with=FALSE]
    # }else if(x.chrom%in%c("Xip","Xiq")){
    #   test.x<-combine.bool.dt[combine.bool.dt$cohort%in%c(chrt)&
    #                             combine.bool.dt$sample_id%in%xi.bool.dt$sample_id,
    #                           x.chrom,with=FALSE]
    # }else{
    #   test.x<-combine.bool.dt[combine.bool.dt$cohort%in%c(chrt),x.chrom,with=FALSE]
    # }
    for(auto in c(x.chroms,"Xiq","Xip","Yp","Yq")){
      
      if((x.chrom%in%c("Yp","Yq")|auto%in%c("Yp","Yq"))&!(
        (x.chrom%in%c("Yp","Yq")&auto%in%c("Xip","Xiq"))|
        (auto%in%c("Yp","Yq")&x.chrom%in%c("Xip","Xiq")))){
        test.auto<-combine.bool.dt[combine.bool.dt$cohort%in%c(chrt)&
                                     combine.bool.dt$sample_id%in%dat.mat.y$sample_id,
                                   auto,with=FALSE]
        test.x<-combine.bool.dt[combine.bool.dt$cohort%in%c(chrt)&
                                  combine.bool.dt$sample_id%in%dat.mat.y$sample_id,
                                x.chrom,with=FALSE]
      }else if((x.chrom%in%c("Xip","Xiq")|auto%in%c("Xip","Xiq"))&!(
        (x.chrom%in%c("Xip","Xiq")&auto%in%c("Yp","Yq"))|
        (auto%in%c("Xip","Xiq")&x.chrom%in%c("Yp","Yq")))){
        test.auto<-combine.bool.dt[combine.bool.dt$cohort%in%c(chrt)&
                                     combine.bool.dt$sample_id%in%xi.bool.dt$sample_id,
                                   auto,with=FALSE]
        test.x<-combine.bool.dt[combine.bool.dt$cohort%in%c(chrt)&
                                  combine.bool.dt$sample_id%in%xi.bool.dt$sample_id,
                                x.chrom,with=FALSE]
      }else if(!x.chrom%in%c("Xip","Xiq","Yp","Yq")&
               !auto%in%c("Xip","Xiq","Yp","Yq")){
        test.auto<-combine.bool.dt[combine.bool.dt$cohort%in%c(chrt),auto,with=FALSE]
        test.x<-combine.bool.dt[combine.bool.dt$cohort%in%c(chrt),x.chrom,with=FALSE]
      }else if((x.chrom%in%c("Xip","Xiq")&auto%in%c("Yp","Yq"))|
               (x.chrom%in%c("Yp","Yq")&auto%in%c("Xip","Xiq"))){
        test.auto<-data.table(x=c(FALSE))
        test.x<-data.table(x=c(FALSE))
      }
      # test.table<-table(test.x[[1]],test.auto[[1]])
      # chisq.out<-chisq.test(test.table)
      
      hypergeom_p<-hypergeom_test(sum(test.x&test.auto),sum(test.x),nrow(test.x),
                          sum(test.auto))
      
      tmp.table<-data.table(chrt=chrt,p_val=hypergeom_p,
                            x_true=sum(test.x[[1]]),x_false=nrow(test.x)-sum(test.x[[1]]),
                            auto_true=sum(test.auto[[1]]),auto_false=nrow(test.auto)-sum(test.auto[[1]]),
                            x_chrom=x.chrom,
                            intersect_size=sum(test.x[[1]]&test.auto[[1]]),
                            xor_x=sum(!(test.x[[1]]&test.auto[[1]])&(test.x[[1]])),
                            xor_auto=sum(!(test.x[[1]]&test.auto[[1]])&(test.auto[[1]])),
                            autosome=auto)
      chisq.stat.table<-rbind(chisq.stat.table,tmp.table)
    }
  }
}

chisq.stat.table[,"padj":=p.adjust(p_val),by=c("chrt","x_chrom")]
chisq.stat.table$intersect_perc<-chisq.stat.table$intersect_size/chisq.stat.table$auto_true

chisq.sub<-chisq.stat.table[!((grepl("Xa",chisq.stat.table$x_chrom)&grepl("Xa",chisq.stat.table$autosome))|
                                (grepl("Xi",chisq.stat.table$x_chrom)&grepl("Xi",chisq.stat.table$autosome))|
                                (grepl("Y",chisq.stat.table$x_chrom)&grepl("Y",chisq.stat.table$autosome)))]
write.table(chisq.sub,"/czlab/mleventh/TCGA_phase/X_chrom_deseq/aneuploidy_test_hypergeom_XY_only_overrep.txt",
            sep='\t',quote=F,row.names=F)

chisq.sub$group<-paste0(gsub("p|q","",chisq.sub$x_chrom)," vs ",gsub("p|q","",
                                                                     chisq.sub$autosome))

qval.mat<-tidyr::pivot_wider(chisq.sub[,c("chrt","padj","group"),
                                       with=FALSE],names_from = chrt,                
                             values_from = padj,
                             values_fn = min)

breaks<-c(seq(0,1,
              length.out=52))

# col_fun = colorRamp2(c(seq(0,1,
#                            length.out=52)),
#                      colorRampPalette(c("white","red"))(52))
qval.mat.plot<-data.matrix(qval.mat[,2:ncol(qval.mat),with=FALSE])

rownames(qval.mat.plot)<-qval.mat$group
col_fun = circlize::colorRamp2(c(seq(1,0.1,length.out=1),
                                 seq(0.1,min(qval.mat.plot),length.out=49)),
                               colorRampPalette(c("white","red"))(50))

pdf(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/plots/Xa_vs_xi_vs_y_hypergeom_disjoint_overrep.pdf"),
    width=7.010417,height=1.437500)


p1<-Heatmap(qval.mat.plot,
            name="FDR-adjusted\np-value",
            cell_fun = function(j, i, x, y, w, h, col) { # add text to each grid
              grid.text(paste0(round(qval.mat.plot[i, j],2)), x, y,
                        gp = gpar(fontsize = 6))
            },
            heatmap_legend_param = list(labels_gp = gpar(fontsize = 6),
                                        title_gp = gpar(fontsize = 6, fontface = "bold")),
            row_names_gp = gpar(fontsize = 6),
            column_names_gp = gpar(fontsize = 6),
            column_names_centered = TRUE,
            #breaks=breaks,
            #color=cols,
            col=col_fun,
            show_row_names = TRUE,
            show_column_names=TRUE,
            column_names_rot = 30,
            cluster_rows = FALSE,
            cluster_columns = FALSE)
draw(p1)
dev.off()


## replot for just CRC in fig 2
merge.table<-fread("/czlab/mleventh/TCGA_phase/X_chrom_deseq/recover/arm_aneu_scores_xaiy.txt")

merge.table.mat<-data.matrix(merge.table[merge.table$cohort%in%c("CRC"),
                                         !colnames(merge.table)%in%
                               c("sample_id","cohort","aneuploidy_score","PAR1","PAR2",
                                 "sex"),
                               with=FALSE])

col_fun = colorRamp2(c(seq(-1,0,length.out=ceiling(51/2)+1),
                       seq(0,1,
                           length.out=floor(51/2))),
                     colorRampPalette(c("blue","white","red"))(52))

arm.dist<-dist(merge.table.mat[,c("Xap","Xaq")])
armclust<-hclust(arm.dist)

pdf(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/plots/CRC_Xa_aneuploid.pdf"),
    width=7.010417,height=1.437500)

p1<-Heatmap(merge.table.mat,
            name="Copy number\nstatus",
            #cluster_rows = armclust,
            cluster_columns = FALSE,
            heatmap_legend_param = list(labels_gp = gpar(fontsize = 6),
                                        titles_gp = gpar(fontsize=6),
                                        title_gp = gpar(fontsize=6,fontface="bold"),
                                        color_bar = "discrete", 
                                        at = c(NA, -1, 0, 1), 
                                        labels = c("N/A","Loss", "None", "Gain")),
            row_names_gp = gpar(fontsize = 6),
            column_names_gp = gpar(fontsize = 6),
            column_names_centered = TRUE, 
            cluster_rows=armclust,
            #breaks=breaks,
            #color=cols,
            col=col_fun,
            show_row_names = TRUE,
            show_column_names=TRUE,
            column_names_rot = 60,
            use_raster=TRUE,raster_quality=5
            #cluster_columns = FALSE
)

draw(p1, annotation_legend_side = "right")
dev.off()
