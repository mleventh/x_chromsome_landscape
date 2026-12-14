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
dat.mat.a.fem<-dat.mat.a[gsub("-[0-9A-Z]+$","",dat.mat.a$sample_id)%in%
                           participant.tables$submitter_id[
                             participant.tables$gender%in%c("female")],]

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

## write cutoffs
cutoff.table<-data.table(sample_id=dat.mat.a.fem$sample_id,
                         min_val=auto.medians-auto.hap.stdev,
                         max_val=auto.medians+auto.hap.stdev)

write.table(cutoff.table,"/czlab/mleventh/TCGA_phase/X_chrom_deseq/cutoff_tables_for_taiqi/female_CN_cutoffs.txt",
            sep='\t',quote=F,row.names=F)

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

auto.bool.loss<-round(combine.auto)<round(auto.medians.combine-auto.stdev)
auto.bool.dt<-as.data.table(auto.bool.loss)
auto.bool.dt$cohort<-dat.mat.a.fem$cohort

loss.mat.auto<-auto.bool.dt[,lapply(.SD,mean,na.rm=TRUE),by=c("cohort"),
                            .SDcols=colnames(auto.bool.dt)[
                              !colnames(auto.bool.dt)%in%c("cohort")]]

combine.x<-dat.mat.X[dat.mat.X$sample_id%in%
                       dat.mat.a.fem$sample_id,c("Xap","Xaq","Xip","Xiq")]
x.bool.gain<-round(combine.x)>round(auto.medians+auto.hap.stdev)
x.bool.dt<-as.data.table(x.bool.gain)
x.bool.dt$cohort<-dat.mat.a.fem$cohort

gain.mat.x<-x.bool.dt[,lapply(.SD,mean,na.rm=TRUE),by=c("cohort"),
                      .SDcols=colnames(x.bool.dt)[
                        !colnames(x.bool.dt)%in%c("cohort")]]

x.bool.loss<-round(combine.x)<round(auto.medians-auto.hap.stdev)&round(combine.x)==0
x.bool.dt<-as.data.table(x.bool.loss)
x.bool.dt$X<-x.bool.dt$Xip&x.bool.dt$Xiq
x.bool.dt$cohort<-dat.mat.a.fem$cohort

loss.mat.x<-x.bool.dt[,lapply(.SD,mean,na.rm=TRUE),by=c("cohort"),
                      .SDcols=colnames(x.bool.dt)[
                        !colnames(x.bool.dt)%in%c("cohort")]]

# combo.mat<-cbind(gain.mat.x[,2:(ncol(gain.mat.x))],
#                  gain.mat.auto[,autosome.order,with=FALSE])
combo.mat<-cbind(gain.mat.auto[,autosome.order,with=FALSE],
                 gain.mat.x[,2:(ncol(gain.mat.x))])

breaks<-c(seq(0,1,length.out=50))

col_fun = colorRamp2(c(seq(0,0.1,length.out=3),
                       seq(0.1,1,length.out=47)),
                     colorRampPalette(c("white","red"))(50))
rownames(combo.mat)<-gain.mat.x$cohort

# combo.mat.loss<-cbind(loss.mat.x[,2:(ncol(loss.mat.x))],
#                  loss.mat.auto[,autosome.order,with=FALSE])

combo.mat.loss<-cbind(loss.mat.auto[,autosome.order,with=FALSE],
                      loss.mat.x[,2:(ncol(loss.mat.x))])

breaks<-c(seq(0,1,length.out=50))

col_fun_loss = colorRamp2(c(seq(0,0.1,length.out=3),
                            seq(0.1,1,length.out=47)),
                          colorRampPalette(c("white","blue"))(50))
rownames(combo.mat.loss)<-loss.mat.x$cohort

# condition.cols<-data.frame(factor(c(rep("autosome",length(autosome.order)),
#                                     rep("X",4)),
#                                   levels=c("autosome","X")))

condition.cols<-data.frame(factor(c(rep(seq(1,12),each=2),
                                    "13q","14q","15q",
                                    rep(seq(16,20),each=2),
                                    "21q","22q",
                                    rep("Xa",2),rep("Xi",2)),
                                  levels=c(seq(1,12),"13q","14q","15q",
                                           seq(16,20),"21q","22q","Xa","Xi")))
sort.order<-rownames(combo.mat)[order(rownames(combo.mat))]
sort.order.new<-c(sort.order[!sort.order%in%c("BRCA","OV","CESC","UCEC","UCS")],
                  c("BRCA","CESC","OV","UCEC","UCS"))

combo.mat.resort<-combo.mat[match(sort.order.new,rownames(combo.mat)),]
rownames(combo.mat.resort)<-sort.order.new

sort.order<-rownames(combo.mat.loss)[order(rownames(combo.mat.loss))]
sort.order.new<-c(sort.order[!sort.order%in%c("BRCA","OV","CESC","UCEC","UCS")],
                  c("BRCA","CESC","OV","UCEC","UCS"))

combo.mat.resort.loss<-combo.mat.loss[match(sort.order.new,rownames(combo.mat.loss)),]
rownames(combo.mat.resort.loss)<-sort.order.new

neutral.mat<-1-combo.mat.resort-combo.mat.resort.loss
col_fun_neut = colorRamp2(c(seq(0,1,length.out=50)),
                          colorRampPalette(c("white"))(50))

## split the males
# condition.rows<-data.frame(factor(c(rep("shared",24),
#                                     "Breast",
#                                     rep("split",4)),
#                                   levels=c("shared","Breast","split")))
condition.rows<-data.frame(factor(sort.order.new,
                                  levels=sort.order.new))

ha = rowAnnotation(foo = anno_text(month.name, gp = gpar(fontsize = 1:12+4)))

tgt.width<-8.3492
tgt.height<-5.2976
conv.factor<-1/25.4
maxrow<-31 ## 29 female cohorts
pdf("/czlab/mleventh/TCGA_phase/X_chrom_deseq/plots/cohort_arm_clust_female_barplot_nogrid_y_fix_resort_triangle.pdf",
    width=tgt.width/2,height=5.2976)
# pdf("/czlab/mleventh/TCGA_phase/X_chrom_deseq/plots/cohort_arm_clust_female_resize.pdf",
#     width=4,height=conv.dims$slope*maxrow + conv.dims$intercept)

p1<-Heatmap(data.matrix(combo.mat.resort),
            name="Percent with gain",
            row_names_side="left",
            column_names_side="top",
            height=unit(0.11,"in")*maxrow,
            width=unit(0.07,"in")*ncol(combo.mat.resort),
            cell_fun = function(j, i, x, y, w, h, f) {
              # draw graphics in each cell
              # upper triangle
              grid.polygon(unit.c(x - w*0.5, x - w*0.5, x + w*0.5),
                           unit.c(y - h*0.5, y + h*0.5, y + h*0.5),
                           gp = gpar(#col = "black", 
                             col="transparent",
                                     fill = col_fun(combo.mat.resort[i, j,
                                                                             with=FALSE])))
              # lower triangle
              grid.polygon(unit.c(x - w*0.5, x + w*0.5, x + w*0.5),
                           unit.c(y - h*0.5, y - h*0.5, y + h*0.5),
                           gp = gpar(col = "transparent", 
                                     fill = col_fun_loss(
                             combo.mat.resort.loss[i, j,with=FALSE])))
            },
            row_split=condition.rows,
            row_title = NULL,
            #row_gap = unit(3, "mm"),
            row_gap=unit(c(rep(1,23),3,3,rep(1,4)),"mm"),
            column_split=condition.cols,
            column_title = c(seq(1,12),"13q","14q","15q",
                             seq(16,20),"21q","22q","Xa","Xi"),
            column_title_gp = gpar(fontsize=6),
            #column_gap=c(rep(unit(0.5,"mm"),22),unit(2,"mm"),unit(0.5,"mm")),
            column_gap=unit(c(rep(0.25,21),2,0.25),"mm"),
            cluster_row_slices=FALSE,
            cluster_column_slices=FALSE,
            heatmap_legend_param = list(labels_gp = gpar(fontsize = 6),
                                        title_gp = gpar(fontsize = 6, fontface = "bold")),
            row_names_gp = gpar(fontsize = 6),
            column_names_gp = gpar(fontsize = 6),
            #left_annotation=row_ha,
            #breaks=breaks,
            col = colorRamp2(c(0, 3), c("white", "white")),
            cluster_rows=FALSE,
            #col=col_fun,
            #left_annotation = row_ha,
            show_row_names = TRUE,
            show_column_names=FALSE,
            column_names_rot = 90,
            show_heatmap_legend = FALSE,
            cluster_columns = FALSE,
            use_raster=FALSE#, raster_quality=5#, 
            #raster_by_magick=TRUE
)

blank_space_anno = HeatmapAnnotation(
  empty = anno_empty(border = FALSE, height = unit(0.22+0.5/25.4, "in")),
  which = "column" # specify that it is a column annotation
)

ht_opt("TITLE_PADDING" = unit(c(1, 1), "mm")) 

lgd = packLegend(
  # Legend(title = "Percent with gain", fill = "red"),
  # Legend(title = "Percent with loss", fill = "#a6cee3"),
  # Legend(title = "Percent with no change",fill="white")
  Legend(at = c(0,0.25,0.5,0.75,1), title = "Percent gain", 
         col_fun=col_fun,
         labels_gp = gpar(fontsize=6),
         title_gp = gpar(fontsize=6,fontface="bold")),
  Legend(at = c(0,0.25,0.5,0.75,1), title = "Percent loss", 
         col_fun=col_fun_loss,
         labels_gp = gpar(fontsize=6),
         title_gp = gpar(fontsize=6,fontface="bold"))
)

draw(p1 %v% blank_space_anno, heatmap_legend_list = lgd
     )
dev.off()



## limit to cohorts with at least 20 in male and female WIP
# combo.mat.resort.limit<-combo.mat.resort[!rownames(combo.mat.resort)%in%
#                                            c("ESCA","MESO","CHOL",
#                                              "DLBC")]
# rownames(combo.mat.resort.limit)<-rownames(combo.mat.resort)[
#   !rownames(combo.mat.resort)%in%c("ESCA","BRCA","MESO","CHOL","DLBC")]
# combo.mat.resort.limit<-combo.mat.resort[!rownames(combo.mat.resort)%in%
#                                            c("ESCA","MESO","CHOL",
#                                              "DLBC")]
# 
# sort.order<-rownames(combo.mat.resort.limit)[order(rownames(combo.mat.resort.limit))]
# sort.order.new<-c(sort.order[!sort.order%in%c("OV","CESC","UCEC","UCS","BRCA")],
#                   c("BRCA","CESC","OV","UCEC","UCS"))
# 
# combo.mat.resort.limit<-combo.mat.resort.limit[match(sort.order.new,rownames(combo.mat.resort.limit)),]
# rownames(combo.mat.resort.limit)<-sort.order.new

## repeat, plotting male with PARs and Y
arm.dist.nocent<-arm.dist[!arm.dist$chr_arm%in%c("13p","14p","15p",
                                                 "21p","22p","PAR1",
                                                 "PAR2"),]
y.arms<-fread("/czlab/mleventh/TCGA_phase/X_chrom_deseq/median_CNY_by_sample_chr_arm_norm.txt")
y.arms$chr_arm<-gsub("chr","",y.arms$chr_arm)

y.arms<-merge(y.arms,ov.pur.ploid[,c("tumor_submitter_id","cohort")],
              by.x="sample_id",by.y="tumor_submitter_id")

# par.arms<-fread("/czlab/mleventh/TCGA_phase/X_chrom_deseq/median_PAR_by_sample_chr_arm.txt")
# par.arms<-merge(par.arms,ov.pur.ploid[,c("tumor_submitter_id","cohort")],
#                 by.x="sample_id",by.y="tumor_submitter_id")
# 
# par.brca<-fread("/czlab/mleventh/TCGA_phase/X_chrom_deseq/median_PAR_by_sample_chr_arm_male_BRCA.txt")
# par.brca<-merge(par.brca,ov.pur.ploid[,c("tumor_submitter_id","cohort")],
#                 by.x="sample_id",by.y="tumor_submitter_id")
# 
# par.arms<-rbind(par.arms[!par.arms$cohort%in%c("BRCA"),],
#                 par.brca[par.brca$cohort%in%c("BRCA"),])

arm.dist.nocent<-rbind(arm.dist.nocent,y.arms#,par.arms
)

dat.mat.a<-tidyr::pivot_wider(arm.dist.nocent[
  arm.dist.nocent$haplotype%in%c("A")&
    !grepl("X|Y",arm.dist.nocent$chr_arm)],
  names_from = chr_arm, values_from = haplotype_mean)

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
    grepl("Xa",arm.dist.nocent$chr_arm)],
  names_from = chr_arm, values_from = haplotype_mean)

dat.mat.y<-tidyr::pivot_wider(arm.dist.nocent[
  arm.dist.nocent$haplotype%in%c("A")&
    grepl("Y",arm.dist.nocent$chr_arm)],
  names_from = chr_arm, values_from = haplotype_mean)

dat.mat.a.fem<-dat.mat.a[gsub("-[0-9A-Z]+$","",dat.mat.a$sample_id)%in%
                           participant.tables$submitter_id[
                             participant.tables$gender%in%c("male")]&
                           dat.mat.a$sample_id%in%dat.mat.y$sample_id&
                           dat.mat.a$sample_id%in%dat.mat.b$sample_id&
                           dat.mat.a$sample_id%in%dat.mat.X$sample_id,]

male.count<-as.data.table(dat.mat.a.fem)[,.N,by=c("cohort")]

#split = data.frame(rep(c("A", "B"), 9), rep(c("C", "D"), each = 9))
autosome.order<-c("1p","1q","2p","2q","3p","3q","4p","4q","5p","5q",
                  "6p","6q","7p","7q","8p","8q","9p","9q",
                  "10p","10q","11p","11q","12p","12q","13q","14q","15q",
                  "16p","16q","17p","17q","18p","18q","19p","19q",
                  "20p","20q","21q","22q"#,"PAR1","PAR2"
)
## hierarchcically cluster by X chromosome
auto.medians<-matrixStats::rowMedians(data.matrix(cbind(dat.mat.a.fem[,4:(ncol(dat.mat.a))],
                                                        dat.mat.b[dat.mat.b$sample_id%in%
                                                                    dat.mat.a.fem$sample_id,4:(ncol(dat.mat.b))])),na.rm=TRUE)

auto.medians.combine<-matrixStats::rowMedians(data.matrix(dat.mat.a.fem[,4:(ncol(dat.mat.a))]+
                                                            dat.mat.b[dat.mat.b$sample_id%in%
                                                                        dat.mat.a.fem$sample_id,4:(ncol(dat.mat.b))]),na.rm=TRUE)
auto.stdev<-apply(data.matrix(dat.mat.a.fem[,4:(ncol(dat.mat.a))]+
                                dat.mat.b[dat.mat.b$sample_id%in%
                                            dat.mat.a.fem$sample_id,
                                          4:(ncol(dat.mat.b))]),1,stats::mad,
                  na.rm=TRUE)
auto.hap.stdev<-apply(data.matrix(cbind(dat.mat.a.fem[,4:(ncol(dat.mat.a))],
                                        dat.mat.b[dat.mat.b$sample_id%in%
                                                    dat.mat.a.fem$sample_id,
                                            4:(ncol(dat.mat.b))])),1,stats::mad,
                      na.rm=TRUE)

breaks<-c(seq(0,1,length.out=ceiling(51/2)+1),
          seq(1,2,
              length.out=floor(51/2)))

col_fun = colorRamp2(c(seq(0,1,length.out=ceiling(51/2)+1),
                       seq(1,2,
                           length.out=floor(51/2))),
                     colorRampPalette(c("blue","white","red"))(52))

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

auto.bool.loss<-round(combine.auto)<round(auto.medians.combine-auto.stdev)
auto.bool.dt<-as.data.table(auto.bool.loss)
auto.bool.dt$cohort<-dat.mat.a.fem$cohort

loss.mat.auto<-auto.bool.dt[,lapply(.SD,mean,na.rm=TRUE),by=c("cohort"),
                            .SDcols=colnames(auto.bool.dt)[
                              !colnames(auto.bool.dt)%in%c("cohort")]]

combine.x<-dat.mat.X[dat.mat.X$sample_id%in%
                       dat.mat.a.fem$sample_id,c("Xap","Xaq")]
x.bool.gain<-round(combine.x)>round(auto.medians+auto.hap.stdev)
x.bool.dt<-as.data.table(x.bool.gain)
x.bool.dt$cohort<-dat.mat.a.fem$cohort

gain.mat.x<-x.bool.dt[,lapply(.SD,mean,na.rm=TRUE),by=c("cohort"),
                      .SDcols=colnames(x.bool.dt)[
                        !colnames(x.bool.dt)%in%c("cohort")]]

x.bool.loss<-round(combine.x)<round(auto.medians-auto.hap.stdev)&round(combine.x)==0
x.bool.dt<-as.data.table(x.bool.loss)
x.bool.dt$X<-dat.mat.a.fem$Xp&dat.mat.a.fem$Xq
x.bool.dt$cohort<-dat.mat.a.fem$cohort

loss.mat.x<-x.bool.dt[,lapply(.SD,mean,na.rm=TRUE),by=c("cohort"),
                      .SDcols=colnames(x.bool.dt)[
                        !colnames(x.bool.dt)%in%c("cohort")]]

combine.y<-dat.mat.y[dat.mat.y$sample_id%in%
                       dat.mat.a.fem$sample_id,c("Yp","Yq")]
# 
# copy.y<-copy(combine.y)
# copy.y$auto_medians<-auto.medians
# copy.y$median_ceil<-round(auto.medians+auto.hap.stdev)
# copy.y$median_floor<-round(auto.medians-auto.hap.stdev)
# copy.y$Yp_round<-round(copy.y$Yp)
# copy.y$Yq_round<-round(copy.y$Yq)
# p.gain.round<-which(copy.y$Yp_round>copy.y$median_ceil)

y.bool.gain<-round(combine.y)>round(auto.medians+auto.hap.stdev)
y.bool.dt<-as.data.table(y.bool.gain)
y.bool.dt$cohort<-dat.mat.y$cohort[dat.mat.y$sample_id%in%
                                     dat.mat.a.fem$sample_id]

gain.mat.y<-y.bool.dt[,lapply(.SD,mean,na.rm=TRUE),by=c("cohort"),
                      .SDcols=colnames(y.bool.dt)[
                        !colnames(y.bool.dt)%in%c("cohort")]]

y.bool.loss<-round(combine.y)<round(auto.medians-auto.hap.stdev)&round(combine.y)==0
y.bool.dt<-as.data.table(y.bool.loss)
y.bool.dt$Y<-y.bool.dt$Yp&y.bool.dt$Yq
y.bool.dt$cohort<-dat.mat.y$cohort[dat.mat.y$sample_id%in%
                                                     dat.mat.a.fem$sample_id]

loss.mat.y<-y.bool.dt[,lapply(.SD,mean,na.rm=TRUE),by=c("cohort"),
                      .SDcols=colnames(y.bool.dt)[
                        !colnames(y.bool.dt)%in%c("cohort")]]

gain.mat.y<-gain.mat.y[match(gain.mat.auto$cohort,
                             gain.mat.y$cohort)]
loss.mat.y<-loss.mat.y[match(loss.mat.auto$cohort,
                             loss.mat.y$cohort)]

combo.mat<-cbind(gain.mat.auto[,autosome.order
                               ,with=FALSE],
                 gain.mat.x[,2:(ncol(gain.mat.x))],
                 gain.mat.y[,2:(ncol(gain.mat.y))])

breaks<-c(seq(0,1,length.out=50))

col_fun = colorRamp2(c(seq(0,0.1,length.out=3),
                       seq(0.1,1,length.out=47)),
                     colorRampPalette(c("white","red"))(50))
rownames(combo.mat)<-gain.mat.x$cohort

# combo.mat.loss<-cbind(loss.mat.auto[,autosome.order[1:(length(autosome.order)-2)],
#                                     with=FALSE],
#                       loss.mat.x[,2:(ncol(loss.mat.x))],
#                       loss.mat.auto[,autosome.order[
#                         (length(autosome.order)-1):length(autosome.order)],
#                                     with=FALSE])

combo.mat.loss<-cbind(loss.mat.auto[,autosome.order,
                                    with=FALSE],
                      loss.mat.x[,2:(ncol(loss.mat.x))],
                      loss.mat.y[,2:(ncol(loss.mat.y)),
                                 with=FALSE])

breaks<-c(seq(0,1,length.out=50))

col_fun_loss = colorRamp2(c(seq(0,0.1,length.out=3),
                            seq(0.1,1,length.out=47)),
                          colorRampPalette(c("white","blue"))(50))
rownames(combo.mat.loss)<-loss.mat.x$cohort

## triangle man, triangle man, triangle man hates heatmap man
## they have a fight, triangle wins, triangle map

# condition.cols<-data.frame(factor(c(rep("autosome",length(autosome.order)),
#                                     rep("X",4)),
#                                   levels=c("autosome","X")))
condition.cols<-data.frame(factor(c(rep(seq(1,12),each=2),
                                    "13q","14q","15q",
                                    rep(seq(16,20),each=2),
                                    "21q","22q",
                                    rep("Xa",2),rep("Y",2)),
                                  levels=c(seq(1,12),"13q","14q","15q",
                                           seq(16,20),"21q","22q","Xa","Y")))

# combo.mat.resort<-combo.mat[c(which(
#   !rownames(combo.mat)%in%c("PRAD","TGCT")),which(
#     rownames(combo.mat)%in%c("PRAD","TGCT"))),]
# rownames(combo.mat.resort)<-rownames(combo.mat)[c(which(
#   !rownames(combo.mat)%in%c("PRAD","TGCT")),which(
#     rownames(combo.mat)%in%c("PRAD","TGCT")))]

sort.order<-rownames(combo.mat)[order(rownames(combo.mat))]
sort.order.new<-c(sort.order[!sort.order%in%c("BRCA","PRAD","TGCT")],
                  c("BRCA","PRAD","TGCT"))

combo.mat.resort<-combo.mat[match(sort.order.new,rownames(combo.mat)),]
rownames(combo.mat.resort)<-sort.order.new

sort.order<-rownames(combo.mat.loss)[order(rownames(combo.mat.loss))]
sort.order.new<-c(sort.order[!sort.order%in%c("BRCA","PRAD","TGCT")],
                  c("BRCA","PRAD","TGCT"))

combo.mat.loss.resort<-combo.mat.loss[match(sort.order.new,rownames(combo.mat.loss)),]
rownames(combo.mat.loss.resort)<-sort.order.new

neutral.mat<-1-combo.mat.resort-combo.mat.loss.resort
col_fun_neut = colorRamp2(c(seq(0,1,length.out=50)),
                          colorRampPalette(c("white"))(50))

## split the males
# condition.rows<-data.frame(factor(c(rep("shared",25),
#                                                     rep("split",2)),
#                                                   levels=c("shared","split")))

condition.rows<-data.frame(factor(sort.order.new,
                                  levels=sort.order.new))

conv.factor<-1/25.4
maxrow<-29*2 ## 29 female cohorts
tgt.width<-8.3492
tgt.height<-5.2976
conv.factor<-1/25.4
maxrow<-31 ## 29 female cohorts
pdf("/czlab/mleventh/TCGA_phase/X_chrom_deseq/plots/cohort_arm_clust_male_barplot_nogrid_y_fix_resort_triangle.pdf",
    width=tgt.width/2,height=5.2976-0.2256)
# pdf("/czlab/mleventh/TCGA_phase/X_chrom_deseq/plots/cohort_arm_clust_female_resize.pdf",
#     width=4,height=conv.dims$slope*maxrow + conv.dims$intercept)

p1<-Heatmap(data.matrix(combo.mat.resort),
            name="Percent with gain",
            row_names_side="left",
            column_names_side="top",
            height=unit(0.11,"in")*maxrow,
            width=unit(0.07,"in")*ncol(combo.mat.resort),
            cell_fun = function(j, i, x, y, w, h, f) {
              # draw graphics in each cell
              # upper triangle
              grid.polygon(unit.c(x - w*0.5, x - w*0.5, x + w*0.5),
                           unit.c(y - h*0.5, y + h*0.5, y + h*0.5),
                           gp = gpar(#col = "black", 
                             col="transparent",
                             fill = col_fun(combo.mat.resort[i, j,
                                                             with=FALSE])))
              # lower triangle
              grid.polygon(unit.c(x - w*0.5, x + w*0.5, x + w*0.5),
                           unit.c(y - h*0.5, y - h*0.5, y + h*0.5),
                           gp = gpar(col = "transparent", 
                                     fill = col_fun_loss(
                                       combo.mat.resort.loss[i, j,with=FALSE])))
            },
            row_split=condition.rows,
            row_title = NULL,
            #row_gap = unit(3, "mm"),
            row_gap=unit(c(rep(1,23),3,3,rep(1,2)),"mm"),
            column_split=condition.cols,
            column_title = c(seq(1,12),"13q","14q","15q",
                             seq(16,20),"21q","22q","Xa","Y"),
            column_title_gp = gpar(fontsize=6),
            #column_gap=c(rep(unit(0.5,"mm"),22),unit(2,"mm"),unit(0.5,"mm")),
            column_gap=unit(c(rep(0.25,21),2,0.25),"mm"),
            cluster_row_slices=FALSE,
            cluster_column_slices=FALSE,
            heatmap_legend_param = list(labels_gp = gpar(fontsize = 6),
                                        title_gp = gpar(fontsize = 6, fontface = "bold")),
            row_names_gp = gpar(fontsize = 6),
            column_names_gp = gpar(fontsize = 6),
            #left_annotation=row_ha,
            #breaks=breaks,
            col = colorRamp2(c(0, 3), c("white", "white")),
            cluster_rows=FALSE,
            #col=col_fun,
            #left_annotation = row_ha,
            show_row_names = TRUE,
            show_column_names=FALSE,
            column_names_rot = 90,
            show_heatmap_legend = FALSE,
            cluster_columns = FALSE,
            use_raster=FALSE#, raster_quality=5#, 
            #raster_by_magick=TRUE
)

blank_space_anno = HeatmapAnnotation(
  empty = anno_empty(border = FALSE, height = unit(0.22+0.5/25.4, "in")),
  which = "column" # specify that it is a column annotation
)

ht_opt("TITLE_PADDING" = unit(c(1, 1), "mm")) 

lgd = packLegend(
  # Legend(title = "Percent with gain", fill = "red"),
  # Legend(title = "Percent with loss", fill = "#a6cee3"),
  # Legend(title = "Percent with no change",fill="white")
  Legend(at = c(0,0.25,0.5,0.75,1), title = "Percent gain", 
         col_fun=col_fun,
         labels_gp = gpar(fontsize=6),
         title_gp = gpar(fontsize=6,fontface="bold")),
  Legend(at = c(0,0.25,0.5,0.75,1), title = "Percent loss", 
         col_fun=col_fun_loss,
         labels_gp = gpar(fontsize=6),
         title_gp = gpar(fontsize=6,fontface="bold"))
)

draw(p1 %v% blank_space_anno, heatmap_legend_list = lgd
)

dev.off()

## plot LOXi and LOY
## correlate the LOXi and LOY rates
female.loss<-combo.mat.resort.loss

shared.dat<-data.table(Xip=female.loss$Xip[!rownames(female.loss)%in%c("CESC","OV",
                                                              "UCEC","UCS")],
                       Xiq=female.loss$Xiq[!rownames(female.loss)%in%c("CESC","OV",
                                                                      "UCEC","UCS")],
                       Yp=combo.mat.loss.resort$Yp[
                         !rownames(combo.mat.loss.resort)%in%c(
                         "TGCT","PRAD")],
                       Yq=combo.mat.loss.resort$Yq[
                         !rownames(combo.mat.loss.resort)%in%c("TGCT","PRAD")],
                       cohort=rownames(female.loss)[!rownames(female.loss)%in%c("CESC","OV",
                                                               "UCEC","UCS")],
                       Xi=female.loss$X[!rownames(female.loss)%in%c("CESC","OV",
                                                                       "UCEC","UCS")],
                       Y=combo.mat.loss.resort$Y[
                         !rownames(combo.mat.loss.resort)%in%c(
                           "TGCT","PRAD")]
                       )

ggplot(data=shared.dat, aes(y=Y,
                         x=Xi
                         #color=label
)) +
  geom_point(stat="identity")+ 
  theme_classic()+
  ggrepel::geom_text_repel(aes(label=cohort),
                  size=6/.pt)+
  theme(legend.position = "none")+
  theme(axis.text=element_text(size=6,color="black"),
        axis.title=element_text(size=6,color="black"))+
  xlab(paste0('Percent with Xi loss'))+
  ylab('Percent with Y loss')+
  geom_abline(linetype="dashed")+
  scale_x_continuous(breaks=seq(0,0.8,by=0.1))+
  scale_y_continuous(breaks=seq(0,0.8,by=0.1))
  #geom_smooth(method = "lm",color="black") +
  #ggpubr::stat_cor(aes(label = after_stat(rr.label))) 
ggsave(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/LOXi_LOY_rate.pdf"),width=2.6936,height=2.6936)
ggsave(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/LOXi_LOY_rate.png"),width=2.6936,height=2.6936)

ggplot(data=shared.dat, aes(y=Yq,
                            x=Xiq
                            #color=label
)) +
  geom_point(stat="identity")+ 
  theme_classic()+
  ggrepel::geom_text_repel(aes(label=cohort),
                           size=6)+
  theme(legend.position = "none")+
  theme(axis.text=element_text(size=16,color="black"),
        axis.title=element_text(size=18,color="black"))+
  xlab(paste0('Percent with Xiq loss'))+
  ylab('Percent with Yq loss')+
  geom_smooth(method = "lm",color="black") +
  ggpubrstat_cor(aes(label = after_stat(rr.label))) 
ggsave(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/Xq_Yq_loss_rate.pdf"),width=10,height=7)
ggsave(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/Xq_Yq_loss_rate.png"),width=10,height=7)


## limit to cohorts with at least 20 patients

