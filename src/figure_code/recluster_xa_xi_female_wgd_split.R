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
    make_option(c("-c", "--cohort"), type="character", 
                help="cohort",
                default='OV'),
    make_option(c("-g", "--sex"), type="character", 
                help="sex",
                default='female'),
    make_option(c("-t", "--threshold"), type="numeric", 
                help="gain threshold",
                default=1.5),
    make_option(c("-l", "--lthresh"), type="numeric", 
                help="loss threshold",
                default=0.5))))

cohort<-option_list$cohort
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

cohort.list<-c(#"OV",
  "BRCA",#"CESC","UCS",
  "UCEC"
               )
total.wgd.a<-list()
total.nonwgd.a<-list()
total.wgd.b<-list()
total.nonwgd.b<-list()

cohort.rows.wgd<-c()
cohort.rows.nonwgd<-c()

total.wgd.gain<-c()
total.nonwgd.gain<-c()

## molecular annotations
ellrott.anno<-fread("TCGA_subtypes/ellrott_molecular_subtypes_annotated.txt")
sv.anno<-fread("TCGA_subtypes/Sanchez_vega_subtypes.txt")

breaks<-c(seq(0,1,length.out=ceiling(51/2)+1),
          seq(1,2,
              length.out=floor(51/2)))

col_fun <- colorRamp2(c(seq(0,1,length.out=ceiling(51/2)+1),
                        seq(1,2,
                            length.out=floor(51/2))),
                      c(colorRampPalette(c("blue","white","red"))(52)))

# ov.pur.ploid<-fread(glue(
#   "/czdata/mleventh/TCGA_terra_metadata/{cohort}_absolute.tsv"))
ov.pur.ploid<-fread(glue("/czdata/mleventh/TCGA_terra_metadata/abs_review/{cohort}_review.tsv"))

if(c("abs2_manual_review_ploidy")%in%colnames(ov.pur.ploid)){
  ov.pur.ploid$abs2_ploidy_WGS<-as.numeric(ov.pur.ploid$abs2_manual_review_ploidy)
  ov.pur.ploid$abs2_purity_WGS<-as.numeric(ov.pur.ploid$abs2_manual_review_purity)
}
ov.pur.ploid<-ov.pur.ploid[!duplicated(ov.pur.ploid$tumor_submitter_id)]

wgd.tumors<-ov.pur.ploid$tumor_submitter_id[
  ov.pur.ploid$abs2_ploidy_WGS>2.5]
non.wgd.tumors<-ov.pur.ploid$tumor_submitter_id[
  ov.pur.ploid$abs2_ploidy_WGS<=2.5]

## split into a WGD matrix and a non-WGD matrix
for(cohort in c(cohort.list)){
  print(cohort)
  ov.pur.ploid<-fread(glue("/czdata/mleventh/TCGA_terra_metadata/abs_review/{cohort}_review.tsv"))
  
  if(c("abs2_manual_review_ploidy")%in%colnames(ov.pur.ploid)){
    ov.pur.ploid$abs2_ploidy_WGS<-as.numeric(ov.pur.ploid$abs2_manual_review_ploidy)
    ov.pur.ploid$abs2_purity_WGS<-as.numeric(ov.pur.ploid$abs2_manual_review_purity)
  }
  ov.pur.ploid<-ov.pur.ploid[!duplicated(ov.pur.ploid$tumor_submitter_id)]
  
  wgd.tumors<-ov.pur.ploid$tumor_submitter_id[
    ov.pur.ploid$abs2_ploidy_WGS>2.5]
  non.wgd.tumors<-ov.pur.ploid$tumor_submitter_id[
    ov.pur.ploid$abs2_ploidy_WGS<=2.5]
  
  
  segcompile<-fread(glue(
      "/czlab/mleventh/TCGA_phase/{cohort}/AS_CN_analyze/review/all_allele_frac.txt"))
  segcompile$haplotype<-segcompile$haploytpe
  
  ## change resolution to 100kb
  segcompile$CN[segcompile$CN<0]<-0
  segcompile$bin<-floor(segcompile$end/1e5)
  
  segcompile[,"coord_max":=max(end),by=c("sample_id","chr")]
  segcompile[,"CN_100kb":=median(CN,na.rm=TRUE),by=c("sample_id","chr","bin")]
  
  segcompile.sub<-segcompile[segcompile$end%%1e5==0|
                               segcompile$end==segcompile$coord_max,]
  segcompile.sub$haplotype[segcompile.sub$chr%in%c("Xi","Xa")]<-"A"
  
  ## do allele specific ploidies now with X chrom determination at 
  ## arm level
  chr.arms<-fread("/czdata/References/GRCh38/ChrArms.txt")
  
  p.bound<-chr.arms[grep("q",chr.arms$label),c("label","left"),
                    with=FALSE]
  p.bound$chr<-gsub("q|chr","",p.bound$label)
  
  segcompile.merge<-merge(segcompile.sub,p.bound[,c("chr","left"),
                                                 with=FALSE],by=c("chr"),
                          all.x=TRUE)
  segcompile.merge$left[is.na(segcompile.merge$left)&
                          segcompile.merge$chr%in%c("Xa","Xi")]<-chr.arms$left[
                            chr.arms$label%in%c("chrXq")]
  
  segcompile.merge$chr_arm[
    !segcompile.merge$chr%in%c("PAR1","PAR2")]<-paste0(
      segcompile.merge$chr[!segcompile.merge$chr%in%c("PAR1","PAR2")],"p")
  segcompile.merge$chr_arm[
    segcompile.merge$chr%in%c("PAR1","PAR2")]<-segcompile.merge$chr[
      segcompile.merge$chr%in%c("PAR1","PAR2")]
  segcompile.merge$chr_arm[
    which(segcompile.merge$start>=segcompile.merge$left)]<-paste0(segcompile.merge$chr[
      which(segcompile.merge$start>=segcompile.merge$left)],"q")
  
  segcompile.merge[,"haplotype_mean":=median(CN,na.rm=TRUE),by=c("chr_arm","haplotype",
                                                                 "sample_id")]
  segcompile.merge[,"total_cn":=sum(CN,na.rm=TRUE),by=c("chr_arm",
                                                        "sample_id","start",
                                                        "end")]
  segcompile.merge[,"total_mean":=median(total_cn,na.rm=TRUE),by=c("chr_arm",
                                                                   "sample_id")]
  in.mat.a<-fread(glue("/czlab/mleventh/TCGA_phase/{cohort}/AS_CN_analyze/review/Xa_allele_frac.txt"))
  in.mat.b<-fread(glue("/czlab/mleventh/TCGA_phase/{cohort}/AS_CN_analyze/review/Xi_allele_frac.txt"))
  
  ## if ovarian, switch Xa and Xi for TCGA-31-1950-01A
  if(cohort%in%c("OV")){
    xa.replace<-unlist(in.mat.a[["TCGA-31-1950-01A"]])
    xi.replace<-unlist(in.mat.b[["TCGA-31-1950-01A"]])
    
    in.mat.a[["TCGA-31-1950-01A"]]<-xi.replace
    in.mat.b[["TCGA-31-1950-01A"]]<-xa.replace
  }
  
  ## rescale to 100kb bins
  sampcols<-colnames(in.mat.a[,4:ncol(in.mat.a),with=FALSE])
  
  in.mat.a$bin<-floor(in.mat.a$end/1e5)
  in.mat.a.100kb<-in.mat.a[, lapply(.SD,median,na.rm=TRUE), by = bin,
                           .SDcols=sampcols]
  in.mat.b$bin<-floor(in.mat.b$end/1e5)
  in.mat.b.100kb<-in.mat.b[, lapply(.SD,median,na.rm=TRUE), by = bin,
                           .SDcols=sampcols]
  
  in.mat.plot.a<-data.matrix(t(in.mat.a.100kb[,
                                              colnames(in.mat.a.100kb)%in%segcompile.merge$sample_id,
                                              with=FALSE]))
  
  in.mat.plot.b<-data.matrix(t(in.mat.b.100kb[,colnames(in.mat.b.100kb)%in%segcompile.merge$sample_id
                                              ,with=FALSE]))
  
  norm.factor<-segcompile.merge[!grepl("X",segcompile.merge$chr),
                                median(haplotype_mean,na.rm=TRUE),by=c("sample_id")]
  
  norm.factor.sub<-norm.factor[norm.factor$sample_id%in%rownames(in.mat.plot.a)]
  norm.factor.sub.match<-norm.factor.sub[match(rownames(in.mat.plot.a),
                                               norm.factor.sub$sample_id)]
  in.mat.plot.a<-in.mat.plot.a/norm.factor.sub.match$V1
  
  #in.mat.plot.b[is.na(in.mat.plot.b)]<-0
  in.mat.plot.b<-in.mat.plot.b/norm.factor.sub.match$V1
  
  
  if(length(which(rownames(in.mat.plot.a)%in%wgd.tumors))==1){
    in.mat.plot.a.wgd<-t(data.matrix(in.mat.plot.a[rownames(in.mat.plot.a)%in%
                                                     wgd.tumors,]))
  }else{
    in.mat.plot.a.wgd<-in.mat.plot.a[rownames(in.mat.plot.a)%in%wgd.tumors,]
  }
  
  if(length(which(rownames(in.mat.plot.a)%in%wgd.tumors))==1){
    in.mat.plot.b.wgd<-t(data.matrix(in.mat.plot.b[rownames(in.mat.plot.b)%in%
                                                     wgd.tumors,]))
  }else{
    in.mat.plot.b.wgd<-in.mat.plot.b[rownames(in.mat.plot.b)%in%wgd.tumors,]
  }
  
  in.mat.plot.a.nonwgd<-in.mat.plot.a[rownames(in.mat.plot.a)%in%non.wgd.tumors,]
  in.mat.plot.b.nonwgd<-in.mat.plot.b[rownames(in.mat.plot.b)%in%non.wgd.tumors,]
  
  if(nrow(in.mat.plot.b.wgd)>0){
    mean.wgd.mat<-as.data.table(t(in.mat.plot.b.wgd))
    rollmeans.wgd<-mean.wgd.mat[,lapply(.SD,frollmean,10,align="right",
                                        na.rm=TRUE)]
    mean.wgd.mb<-rollmeans.wgd[c(seq(10,nrow(mean.wgd.mat),by=10),
                                 nrow(mean.wgd.mat))]
    gain.rows<-mean.wgd.mb[,apply(.SD, 2, function(x) any(x > gain.thresh|
                                                            x<loss.thresh))]
    gain.rows[is.na(gain.rows)]<-FALSE
  }else{
    gain.rows<-c(FALSE)
    names(gain.rows)<-""
  }
  
  # loss.rows<-mean.wgd.mb[,apply(.SD, 2, function(x) any(x<loss.thresh))]
  # loss.rows[is.na(loss.rows)]<-FALSE
  # 
  # loss.non.rows<-mean.nonwgd.mb[,apply(.SD, 2, function(x) any(x<loss.thresh))]
  # loss.non.rows[is.na(loss.non.rows)]<-FALSE
  
  # mat.a.wgd.gain<-in.mat.plot.a.wgd[
  #   rownames(in.mat.plot.a.wgd)%in%names(gain.rows[gain.rows]),]
  # mat.a.wgd.non<-in.mat.plot.a.wgd[
  #   rownames(in.mat.plot.a.wgd)%in%names(gain.rows[!gain.rows]),]
  
  mat.b.wgd.gain<-in.mat.plot.b.wgd[
    rownames(in.mat.plot.b.wgd)%in%names(gain.rows[gain.rows]),]
  mat.b.wgd.non<-in.mat.plot.b.wgd[
    rownames(in.mat.plot.b.wgd)%in%names(gain.rows[!gain.rows]),]
  # mean.wgd.mb.round<-round(mean.wgd.mb)
  # diffmat<-mean.wgd.mb.round[,lapply(.SD,diff)]
  #in.mat.plot.a.nonwgd<-in.mat.plot.a[rownames(in.mat.plot.a)%in%non.wgd.tumors,]
  in.mat.plot.b.nonwgd<-in.mat.plot.b[rownames(in.mat.plot.b)%in%non.wgd.tumors,]
  
  #if(nrow(in.mat.plot.a.nonwgd)>0){
  if(nrow(in.mat.plot.b.nonwgd)>0){
    # mean.nonwgd.mat<-as.data.table(t(in.mat.plot.a.nonwgd))
    mean.nonwgd.mat<-as.data.table(t(in.mat.plot.b.nonwgd))
    rollmeans.nonwgd<-mean.nonwgd.mat[,lapply(.SD,frollmean,10,align="right",
                                              na.rm=TRUE)]
    mean.nonwgd.mb<-rollmeans.nonwgd[c(seq(10,nrow(mean.nonwgd.mat),by=10),
                                       nrow(mean.nonwgd.mat))]
    gain.rows.non<-mean.nonwgd.mb[,apply(.SD, 2, function(x) any(x > gain.thresh|
                                                                   x<loss.thresh))]
    gain.rows.non[is.na(gain.rows.non)]<-FALSE
  }else{
    gain.rows.non<-c(FALSE)
    names(gain.rows.non)<-""
  }
  
  # mat.a.nonwgd.gain<-in.mat.plot.a.nonwgd[
  #   rownames(in.mat.plot.a.nonwgd)%in%names(gain.rows.non[gain.rows.non]),]
  # mat.a.nonwgd.non<-in.mat.plot.a.nonwgd[
  #   rownames(in.mat.plot.a.nonwgd)%in%names(gain.rows.non[!gain.rows.non]),]
  
  mat.b.nonwgd.gain<-in.mat.plot.b.nonwgd[
    rownames(in.mat.plot.b.nonwgd)%in%names(gain.rows.non[gain.rows.non]),]
  mat.b.nonwgd.non<-in.mat.plot.b.nonwgd[
    rownames(in.mat.plot.b.nonwgd)%in%names(gain.rows.non[!gain.rows.non]),]
  
  # xa.change.wgd<-rep("no Xa CN",nrow(in.mat.plot.a.wgd))
  # xa.change.wgd[rownames(in.mat.plot.a.wgd)%in%rownames(mat.a.wgd.gain)]<-"Xa CN"
  # 
  # xa.change.nonwgd<-rep("no Xa CN",nrow(in.mat.plot.a.nonwgd))
  # xa.change.nonwgd[rownames(in.mat.plot.a.nonwgd)%in%rownames(mat.a.nonwgd.gain)]<-"Xa CN"
  
  xa.change.wgd<-rep("no Xi CN",nrow(in.mat.plot.b.wgd))
  xa.change.wgd[rownames(in.mat.plot.b.wgd)%in%rownames(mat.b.wgd.gain)]<-"Xi CN"
  
  xa.change.nonwgd<-rep("no Xi CN",nrow(in.mat.plot.b.nonwgd))
  xa.change.nonwgd[rownames(in.mat.plot.b.nonwgd)%in%rownames(mat.b.nonwgd.gain)]<-"Xi CN"
  
  total.wgd.a[[cohort]]<-in.mat.plot.a.wgd
  total.wgd.b[[cohort]]<-in.mat.plot.b.wgd
  total.nonwgd.a[[cohort]]<-in.mat.plot.a.nonwgd
  total.nonwgd.b[[cohort]]<-in.mat.plot.b.nonwgd
  
  # cohort.rows.wgd<-c(cohort.rows.wgd,rep(cohort,nrow(in.mat.plot.a.wgd)))
  # cohort.rows.nonwgd<-c(cohort.rows.nonwgd,rep(cohort,nrow(in.mat.plot.a.nonwgd)))
  
  cohort.rows.wgd<-c(cohort.rows.wgd,rep(cohort,nrow(in.mat.plot.b.wgd)))
  cohort.rows.nonwgd<-c(cohort.rows.nonwgd,rep(cohort,nrow(in.mat.plot.b.nonwgd)))
  
  total.wgd.gain<-c(total.wgd.gain,xa.change.wgd)
  total.nonwgd.gain<-c(total.nonwgd.gain,xa.change.nonwgd)
}

total.wgd.a.df<-do.call("rbind",total.wgd.a)
total.wgd.b.df<-do.call("rbind",total.wgd.b)
total.nonwgd.a.df<-do.call("rbind",total.nonwgd.a)
total.nonwgd.b.df<-do.call("rbind",total.nonwgd.b)

total.gain.rows<-c(total.wgd.gain,total.nonwgd.gain)
total.cohort.rows<-c(cohort.rows.wgd,cohort.rows.nonwgd)

total.a<-rbind(total.wgd.a.df,total.nonwgd.a.df)
total.b<-rbind(total.wgd.b.df,total.nonwgd.b.df)

condition.annos<-data.table(cohort=total.cohort.rows,
                            gain_status=total.gain.rows,
                            sample=rownames(total.a))

write.table(total.a,"/czlab/mleventh/TCGA_phase/female_x_combine/female_Xa_BRCA_UCEC_combine.txt",
            sep='\t',quote=F,row.names=TRUE)
write.table(total.b,"/czlab/mleventh/TCGA_phase/female_x_combine/female_Xi_BRCA_UCEC_combine.txt",
            sep='\t',quote=F,row.names=TRUE)
write.table(condition.annos,"/czlab/mleventh/TCGA_phase/female_x_combine/female_BRCA_UCEC_annotations.txt",
            sep='\t',quote=F,row.names=FALSE)

total.a<-fread("/czlab/mleventh/TCGA_phase/female_x_combine/female_Xa_BRCA_UCEC_combine.txt")

#in.mat.plot.a<-data.matrix(total.a[,2:ncol(total.a),with=FALSE])
in.mat.plot.a<-data.matrix(total.a)
rownames(in.mat.plot.a)<-total.a$V1

total.b<-fread("/czlab/mleventh/TCGA_phase/female_x_combine/female_Xi_BRCA_UCEC_combine.txt")

#in.mat.plot.b<-data.matrix(total.b[,2:ncol(total.b),with=FALSE])
in.mat.plot.b<-data.matrix(total.b)
rownames(in.mat.plot.b)<-total.b$V1

condition.df<-fread("/czlab/mleventh/TCGA_phase/female_x_combine/female_BRCA_UCEC_annotations.txt")

pancan.rna<-fread(cmd="zcat RNAseq_ref/tcga_RSEM_gene_tpm.gz | grep ENSG00000229807.9")
pancan.rna.head<-fread("RNAseq_ref/tcga_RSEM_gene_tpm.gz",
                       nrows=1)
colnames(pancan.rna)<-colnames(pancan.rna.head)
pancan.meta<-fread("RNAseq_ref/probeMap_gencode.v23.annotation.gene.probemap")
tpm.ov.xist<-merge(pancan.rna,pancan.meta,by.x="sample",by.y="id")

exp.match<-tpm.ov.xist[tpm.ov.xist$gene%in%c("XIST"),
                       colnames(tpm.ov.xist)%in%gsub("[A-Z]$","",
                                                     rownames(in.mat.plot.b)),
                       with=FALSE]

exp.df<-data.table(sample_id=colnames(exp.match),XIST=unlist(exp.match))
exp.df<-exp.df[!duplicated(exp.df$sample_id)]

exp.df$`XIST status`<-"XIST expression"
exp.df$`XIST status`[#exp.df$XIST<3
  exp.df$XIST<2]<-"no XIST expression"

if(nrow(exp.df)<nrow(in.mat.plot.b)){
  tmp.df<-data.table(sample_id=gsub("[A-Z]$","",rownames(in.mat.plot.b)[
    !gsub("[A-Z]$","",rownames(
      in.mat.plot.b))%in%exp.df$sample_id]),XIST=NA,
    `XIST status`="unknown XIST expression")
  exp.df<-rbind(exp.df,tmp.df)
}

exp.df.order<-exp.df[match(gsub("[A-Z]$","",rownames(in.mat.plot.b)),
                           exp.df$sample_id)]

ellrott.sub<-ellrott.anno[ellrott.anno$sample_id%in%
                            gsub("-[0-9A-Z]+$","",rownames(in.mat.plot.a))]
ellrott.sub<-ellrott.sub[!is.na(ellrott.sub$Cluster_name),]

ellrott.missing<-data.table(Labels="Not_Applicable",
                            sample_id=gsub("-[0-9A-Z]+$","",
                                           rownames(in.mat.plot.a)[
                                             !gsub("-[0-9A-Z]+$","",
                                                   rownames(in.mat.plot.a))%in%ellrott.sub$sample_id
                                           ]),
                            Cluster_name="Not_Applicable")
ellrott.sub.full<-rbind(ellrott.sub,ellrott.missing)

sv.sub<-sv.anno[sv.anno$SAMPLE_BARCODE%in%
                  gsub("[A-Z]$","",rownames(in.mat.plot.a))]
sv.sub<-sv.sub[!is.na(sv.sub$SUBTYPE)]

if(cohort%in%c("STAD")){
  tmp.sub<-data.table(PATIENT_BARCODE="TCGA-MX-A5UJ",
                      SAMPLE_BARCODE="TCGA-MX-A5UJ-01",
                      SUBTYPE="MSI",
                      DISEASE="STAD")
  sv.sub<-rbind(tmp.sub,sv.sub)
}
sv.missing<-data.table(PATIENT_BARCODE=gsub("-[0-9A-Z]+$",
                                            "",rownames(in.mat.plot.a)[
                                              !gsub("[A-Z]$","",
                                                    rownames(in.mat.plot.a))%in%
                                                sv.sub$SAMPLE_BARCODE]),
                       SAMPLE_BARCODE=gsub("[A-Z]$","",
                                           rownames(in.mat.plot.a)[
                                             !gsub("[A-Z]$","",
                                                   rownames(in.mat.plot.a))%in%
                                               sv.sub$SAMPLE_BARCODE
                                           ]),DISEASE=cohort,
                       SUBTYPE="Not_Applicable")
sv.sub.full<-rbind(sv.sub,sv.missing)

el.subtype<-gsub("_"," ",ellrott.sub.full$Cluster_name)
el.subtype<-gsub("-"," ",el.subtype)
el.subtype<-el.subtype[match(gsub("-[0-9A-Z]+$",
                                  "",rownames(in.mat.plot.a)),
                             ellrott.sub.full$sample_id
)]
names(el.subtype)<-ellrott.sub.full$sample_id[match(gsub("-[0-9A-Z]+$",
                                               "",rownames(in.mat.plot.a)),
                                          ellrott.sub.full$sample_id
)]

sv.subtype<-gsub("_"," ",sv.sub.full$SUBTYPE)
sv.subtype<-gsub("-"," ",sv.subtype)
sv.subtype<-sv.subtype[match(gsub("[A-Z]$",
                                  "",rownames(in.mat.plot.a)),
                             sv.sub.full$SAMPLE_BARCODE
)]
names(sv.subtype)<-sv.sub.full$SAMPLE_BARCODE[match(gsub("[A-Z]$",
                                               "",rownames(in.mat.plot.a)),
                                     sv.sub.full$SAMPLE_BARCODE)]

total.subtypes.comb<-c()
subtype.comb<-c()
all.subs.comb<-c()

for(cohort in unique(condition.df$cohort)){
  ov.pur.ploid<-fread(glue("/czdata/mleventh/TCGA_terra_metadata/abs_review/{cohort}_review.tsv"))
  
  if(c("abs2_manual_review_ploidy")%in%colnames(ov.pur.ploid)){
    ov.pur.ploid$abs2_ploidy_WGS<-as.numeric(ov.pur.ploid$abs2_manual_review_ploidy)
    ov.pur.ploid$abs2_purity_WGS<-as.numeric(ov.pur.ploid$abs2_manual_review_purity)
  }
  ov.pur.ploid<-ov.pur.ploid[!duplicated(ov.pur.ploid$tumor_submitter_id)]
  if(cohort%in%c("LIHC","OV_inocras","OV","ACC","BLCA",
                 "CHOL","KIRP","LUAD","LUSC",
                 "MESO","PAAD","PCPG","SKCM","THCA","THYM","UVM")){
    
    ## ellrott annos
    total.subtypes<-unique(c(unique(ellrott.anno$Cluster_name[
      ellrott.anno$sample_id%in%gsub("-[0-9A-Z]+$",
                                     "",ov.pur.ploid$tumor_submitter_id)
    ])))
    total.subtypes.comb<-c(total.subtypes.comb,total.subtypes)
    all.subs<-unique(c(el.subtype[names(el.subtype)%in%
                                    gsub("-[0-9A-Z]+$",
                                         "",ov.pur.ploid$tumor_submitter_id)]))
    all.subs<-all.subs[match(c("Not Applicable",unique(all.subs[
      !all.subs%in%c("Not Applicable")])[order(unique(all.subs[
        !all.subs%in%c("Not Applicable")]))]),
      all.subs)]
    all.subs.comb<-c(all.subs.comb,all.subs)
    subtype<-el.subtype[names(el.subtype)%in%
                          gsub("-[0-9A-Z]+$",
                               "",ov.pur.ploid$tumor_submitter_id)]
    subtype.comb<-c(subtype.comb,subtype)
  }else{
    ## Sanchez-vega annos
    total.subtypes<-unique(c(unique(sv.anno$SUBTYPE[sv.anno$SAMPLE_BARCODE%in%
                                                      gsub("[A-Z]$","",
                                                           ov.pur.ploid$tumor_submitter_id)])))
    total.subtypes.comb<-c(total.subtypes.comb,total.subtypes)
    all.subs<-unique(c(sv.subtype[names(sv.subtype)%in%
                                    gsub("[A-Z]$",
                                         "",ov.pur.ploid$tumor_submitter_id)]))
    all.subs<-all.subs[match(c("Not Applicable",unique(all.subs[
      !all.subs%in%c("Not Applicable")])[order(unique(all.subs[
        !all.subs%in%c("Not Applicable")]))]),
      all.subs)]
    all.subs.comb<-c(all.subs.comb,all.subs)
    subtype<-sv.subtype[names(sv.subtype)%in%
                          gsub("[A-Z]$",
                               "",ov.pur.ploid$tumor_submitter_id)]
    subtype.comb<-c(subtype.comb,subtype)
  }
}

all.subs.comb<-all.subs.comb[!duplicated(all.subs.comb)]

c25<-list()
color.vec<-c()
c25[["Not Applicable"]]<-"black"
total.subtypes.comb<-total.subtypes.comb[!total.subtypes.comb%in%
                                           c("Not_Applicable")]
for(i in 1:length(total.subtypes.comb)){
  c25[[gsub("_|-"," ",total.subtypes.comb[i])]]<-gsub("_|-"," ",c25.vec[i+1])
}

for(i in 1:length(all.subs.comb)){
  color.vec<-c(color.vec,c25[[all.subs.comb[i]]])
  names(color.vec)[i]<-all.subs.comb[i]
}

# anno.df<-data.frame(Subtype2025 = el.subtype,
#                     Subtype2018 = sv.subtype)
# anno_col_fun = list(Subtype2025 = color.vec[names(color.vec)%in%el.subtype],
#                     Subtype2018=color.vec[names(color.vec)%in%sv.subtype])
anno.df<-data.frame(Subtype = subtype.comb,
                    `XIST status`=exp.df.order[["XIST status"]])
anno_col_fun = list(Subtype = color.vec,
                    XIST.status = c("no XIST expression" = "black",
                                    "unknown XIST expression"="gray50",
                                    "XIST expression" = "#ff7f0e"))

# anno.df<-data.frame(Subtype2025 = el.subtype,
#                     Subtype2018 = sv.subtype,
#                     `XIST status`=exp.df.order[["XIST status"]])
# anno_col_fun = list(Subtype2025 = color.vec[names(color.vec)%in%el.subtype],
#                     Subtype2018=color.vec[names(color.vec)%in%sv.subtype],
#                     XIST.status = c("no XIST expression" = "black",
#                                       "unknown XIST expression"="gray50",
#                                       "XIST expression" = "#ff7f0e"))
row_ha <- HeatmapAnnotation(df=anno.df,
                            col = anno_col_fun,which="row",
                            annotation_legend_param = list(
                              title_gp = gpar(fontsize = 6,
                                              fontface = "bold"), 
                              labels_gp = gpar(fontsize = 6)
                            ),
                            annotation_name_gp=gpar(fontsize=6))

wgd.rows<-rep("no WGD",nrow(in.mat.plot.a))

wgd.tumors<-c()
for(cohort in c("OV","BRCA","UCEC","UCS","CESC"
                )){
  ov.pur.ploid<-fread(glue("/czdata/mleventh/TCGA_terra_metadata/abs_review/{cohort}_review.tsv"))
  
  if(c("abs2_manual_review_ploidy")%in%colnames(ov.pur.ploid)){
    ov.pur.ploid$abs2_ploidy_WGS<-as.numeric(ov.pur.ploid$abs2_manual_review_ploidy)
    ov.pur.ploid$abs2_purity_WGS<-as.numeric(ov.pur.ploid$abs2_manual_review_purity)
  }
  ov.pur.ploid<-ov.pur.ploid[!duplicated(ov.pur.ploid$tumor_submitter_id)]
  
  wgd.tmp<-ov.pur.ploid$tumor_submitter_id[ov.pur.ploid$abs2_ploidy_WGS>=2.5]
  wgd.tumors<-c(wgd.tumors,wgd.tmp)
}
wgd.rows[rownames(in.mat.plot.a)%in%wgd.tumors]<-"WGD"
#condition.rows<-c(rbind(wgd.rows,xa.change))
# condition.rows<-data.frame(factor(wgd.rows,levels=c("WGD","no WGD")),
#                            factor(xa.change,levels=c("Xa CN",
#                                                      "no Xa CN")))

condition.rows<-data.frame(factor(wgd.rows,levels=c("WGD","no WGD")),
                           # factor(condition.df$cohort,levels=c("BRCA","CESC",
                           #                                     "OV","UCEC",
                           #                                     "UCS")),
                           factor(condition.df$gain_status,levels=c("Xi CN",
                                                     "no Xi CN")))

# exp.df$`XIST status`<-factor(exp.df$`XIST status`,levels=c("XIST expression",
#                                                            "no XIST expression",
#                                                            "unknown XIST expression"))
#
# anno_col_fun = list(`XIST status` = c("no XIST expression" = "black",
#                                       "unknown XIST expression"="gray50",
#                                       "XIST expression" = "#ff7f0e"))
# row_ha <- HeatmapAnnotation(df=exp.df[,"XIST status"],
#                             col = anno_col_fun,
#                             show_annotation_name = FALSE,
#                             which="row")

desired.height<-2.1
maxrow<-nrow(in.mat.plot.a)
conv.factor<-1/25.4
cell.len<-(desired.height/conv.factor)*(1/maxrow)#-4 ## 4mm because of whitespaces

conv.dims<-multi_heatmap_convert(row_height=cell.len)

in.mat.plot.a[is.na(in.mat.plot.a)]<-1
in.mat.plot.b[is.na(in.mat.plot.b)]<-1

# pdf("/czlab/mleventh/TCGA_phase/X_chrom_deseq/plots/cohort_arm_clust_female_resize.pdf",
#     width=4,height=conv.dims$slope*maxrow + conv.dims$intercept)

dir.create(glue("/czlab/mleventh/TCGA_phase/female_x_combine/plots"))
# pdf(glue("/czlab/mleventh/TCGA_phase/female_x_combine/plots/female_summary_Xa_Xi_WGD_split.pdf"),
#     width=6.2407,height=3.2696+4*conv.factor)
pdf(glue("/czlab/mleventh/TCGA_phase/female_x_combine/plots/OV_summary_Xa_Xi_WGD_split_Xireclust.pdf"),
    width=6.52,height=3.2696+4*conv.factor)
p1<-Heatmap(in.mat.plot.a,
            name="X:autosome copy ratio",
            row_split=condition.rows,
            row_title = NULL,
            row_gap = unit(1, "mm"),
            heatmap_legend_param = list(labels_gp = gpar(fontsize = 6),
                                        title_gp = gpar(fontsize = 6, fontface = "bold")),
            row_names_gp = gpar(fontsize = 6),
            column_names_gp = gpar(fontsize = 6),
            cluster_row_slices=FALSE,
            #breaks=breaks,
            #color=cols,
            #cluster_rows=merge.all,
            col=col_fun,
            #left_annotation = row_ha,
            show_row_names = FALSE,
            show_column_names=FALSE,
            column_names_rot = 60,
            cluster_columns = FALSE,
            use_raster=TRUE,raster_quality = 5)
p2<-Heatmap(in.mat.plot.b,
            name="X:autosome copy ratio",
            row_split=condition.rows,
            row_title = NULL,
            row_gap = unit(1, "mm"),
            heatmap_legend_param = list(labels_gp = gpar(fontsize = 6),
                                        title_gp = gpar(fontsize = 6, fontface = "bold")),
            row_names_gp = gpar(fontsize = 6),
            column_names_gp = gpar(fontsize = 6),
            cluster_row_slices=FALSE,
            left_annotation = row_ha,
            #breaks=breaks,
            #color=cols,
            #cluster_rows=merge.all,
            col=col_fun,
            show_row_names = FALSE,
            show_column_names=FALSE,
            column_names_rot = 60,
            cluster_columns = FALSE,
            use_raster=TRUE,raster_quality = 5)
draw(p2+p1)
dev.off()

## X only
pdf(glue("/czlab/mleventh/TCGA_phase/female_x_combine/plots/OV_summary_Xi_WGD_split.pdf"),
    width=6.52,height=3.2696+4*conv.factor)
p1<-Heatmap(in.mat.plot.b,
            name="X:autosome copy ratio",
            row_split=condition.rows,
            row_title = NULL,
            row_gap = unit(1, "mm"),
            heatmap_legend_param = list(labels_gp = gpar(fontsize = 6),
                                        title_gp = gpar(fontsize = 6, fontface = "bold")),
            row_names_gp = gpar(fontsize = 6),
            column_names_gp = gpar(fontsize = 6),
            cluster_row_slices=FALSE,
            #breaks=breaks,
            #color=cols,
            #cluster_rows=merge.all,
            col=col_fun,
            left_annotation = row_ha,
            show_row_names = FALSE,
            show_column_names=FALSE,
            column_names_rot = 60,
            cluster_columns = FALSE,
            use_raster=TRUE,raster_quality = 5)
draw(p1)
dev.off()

## subset to basal BRCA and CN high UCEC
brca.pur.ploid<-fread(glue("/czdata/mleventh/TCGA_terra_metadata/abs_review/BRCA_review.tsv"))
# basal.brca.a<-in.mat.plot.a[gsub("-[0-9A-Z]+$","",rownames(in.mat.plot.a))%in%
#                                    ellrott.anno$sample_id[grepl("BRCA",ellrott.anno$Labels)#&
#                                                             #ellrott.anno$Cluster_name%in%c("Basal")
#                                                           ],]
# basal.brca.b<-in.mat.plot.b[gsub("-[0-9A-Z]+$","",rownames(in.mat.plot.b))%in%
#                               ellrott.anno$sample_id[grepl("BRCA",ellrott.anno$Labels)#&
#                                                        #ellrott.anno$Cluster_name%in%c("Basal")
#                                                      ],]

basal.brca.a<-in.mat.plot.a[#gsub("-[0-9A-Z]+$","",rownames(in.mat.plot.a))%in%
                             # ellrott.anno$sample_id&
                              rownames(in.mat.plot.a)%in%brca.pur.ploid$tumor_submitter_id,]
basal.brca.b<-in.mat.plot.b[#gsub("-[0-9A-Z]+$","",rownames(in.mat.plot.b))%in%
                             # ellrott.anno$sample_id&
                              rownames(in.mat.plot.b)%in%brca.pur.ploid$tumor_submitter_id,]

ucec.pur.ploid<-fread(glue("/czdata/mleventh/TCGA_terra_metadata/abs_review/UCEC_review.tsv"))
cn.ucec.a<-in.mat.plot.a[#gsub("-[0-9A-Z]+$","",rownames(in.mat.plot.a))%in%
                          # ellrott.anno$sample_id&
                           rownames(in.mat.plot.a)%in%ucec.pur.ploid$tumor_submitter_id,]
cn.ucec.b<-in.mat.plot.b[#gsub("-[0-9A-Z]+$","",rownames(in.mat.plot.b))%in%
                          # ellrott.anno$sample_id&
                           rownames(in.mat.plot.b)%in%ucec.pur.ploid$tumor_submitter_id,]

wgd.tumors<-c()
wgd.rows.brca<-rep("no WGD",nrow(basal.brca.a))
wgd.rows.ucec<-rep("no WGD",nrow(cn.ucec.a))

for(cohort in c("BRCA","UCEC")){
  ov.pur.ploid<-fread(glue("/czdata/mleventh/TCGA_terra_metadata/abs_review/{cohort}_review.tsv"))
  
  if(c("abs2_manual_review_ploidy")%in%colnames(ov.pur.ploid)){
    ov.pur.ploid$abs2_ploidy_WGS<-as.numeric(ov.pur.ploid$abs2_manual_review_ploidy)
    ov.pur.ploid$abs2_purity_WGS<-as.numeric(ov.pur.ploid$abs2_manual_review_purity)
  }
  ov.pur.ploid<-ov.pur.ploid[!duplicated(ov.pur.ploid$tumor_submitter_id)]
  
  wgd.tmp<-ov.pur.ploid$tumor_submitter_id[ov.pur.ploid$abs2_ploidy_WGS>=2.5]
  wgd.tumors<-c(wgd.tumors,wgd.tmp)
}

wgd.rows.brca[rownames(basal.brca.a)%in%wgd.tumors]<-"WGD"
wgd.rows.ucec[rownames(cn.ucec.a)%in%wgd.tumors]<-"WGD"

ellrott.brca.match<-ellrott.sub.full[match(gsub("-[0-9A-Z]+$","",rownames(basal.brca.a)),
                                           ellrott.sub.full$sample_id)]

subtype.rows.brca<-ellrott.brca.match$Cluster_name
subtype.rows.brca<-gsub("_"," ",subtype.rows.brca)

ellrott.ucec.match<-ellrott.sub.full[match(gsub("-[0-9A-Z]+$","",rownames(cn.ucec.a)),
                                           ellrott.sub.full$sample_id)]
subtype.rows.ucec<-ellrott.ucec.match$Cluster_name
subtype.rows.ucec<-gsub("_"," ",subtype.rows.ucec)

condition.df$gain_status<-gsub(" CN"," CNV",condition.df$gain_status)

condition.rows.brca<-data.frame(factor(subtype.rows.brca,levels=c("Basal","Not Applicable",
                                                                  "LumA",
                                                                    "LumB","Her2"
                                                                    )),
                                factor(wgd.rows.brca,levels=c("WGD","no WGD")),
                           factor(condition.df$gain_status[
                             condition.df$sample%in%rownames(basal.brca.a)
                           ],levels=c("Xi CNV",
                                                                    "no Xi CNV")))

condition.rows.ucec<-data.frame(factor(subtype.rows.ucec,levels=c("CN HIGH",
                                                                  "Not Applicable",
                                                                  "CN LOW",
                                                                    "MSI","POLE"
                                                                  )),
                                factor(wgd.rows.ucec,levels=c("WGD","no WGD")),
                                factor(condition.df$gain_status[
                                  condition.df$sample%in%rownames(cn.ucec.a)
                                ],levels=c("Xi CNV",
                                                                         "no Xi CNV")))

exp.df$`XIST status`<-factor(exp.df$`XIST status`,levels=c("XIST expression",
                                                           "no XIST expression",
                                                           "unknown XIST expression"))

anno_col_fun = list(`XIST status` = c("no XIST expression" = "#bcbec0",
                                      "unknown XIST expression"="gray50",
                                      "XIST expression" = "#ff7f0e"))
row_ha_brca <- HeatmapAnnotation(df=exp.df[exp.df$sample_id%in%
                                    gsub("[A-Z]$","",rownames(basal.brca.a)),
                                    "XIST status"],
                            col = anno_col_fun,
                            show_annotation_name = FALSE,
                            annotation_legend_param = list(
                              title_gp = gpar(fontsize = 6), 
                              labels_gp = gpar(fontsize = 6)
                            ),
                            which="row")

pdf(glue("/czlab/mleventh/TCGA_phase/female_x_combine/plots/BRCA_basal_Xireclust_all_subtype.pdf"),
    width=6.8957/2,height=2.381)

p1<-Heatmap(basal.brca.a,
            name="X:autosome\ncopy ratio",
            row_split=condition.rows.brca,
            row_title = NULL,
            row_gap = unit(1, "mm"),
            heatmap_legend_param = list(labels_gp = gpar(fontsize = 6),
                                        title_gp = gpar(fontsize = 6, fontface = "bold")),
            row_names_gp = gpar(fontsize = 6),
            column_names_gp = gpar(fontsize = 6),
            cluster_row_slices=FALSE,
            #breaks=breaks,
            #color=cols,
            #cluster_rows=merge.all,
            col=col_fun,
            #left_annotation = row_ha_brca,
            show_row_names = FALSE,
            show_column_names=FALSE,
            column_names_rot = 60,
            cluster_columns = FALSE,
            use_raster=TRUE,raster_quality = 5)
p2<-Heatmap(basal.brca.b,
            name="X:autosome\ncopy ratio",
            row_split=condition.rows.brca,
            row_title = NULL,
            row_gap = unit(1, "mm"),
            heatmap_legend_param = list(labels_gp = gpar(fontsize = 6),
                                        title_gp = gpar(fontsize = 6)),
            row_names_gp = gpar(fontsize = 6),
            column_names_gp = gpar(fontsize = 6),
            cluster_row_slices=FALSE,
            #left_annotation = row_ha,
            #breaks=breaks,
            #color=cols,
            #cluster_rows=merge.all,
            col=col_fun,
            show_row_names = FALSE,
            show_column_names=FALSE,
            column_names_rot = 60,
            cluster_columns = FALSE,
            use_raster=TRUE,raster_quality = 5)
draw(p1+p2)
#draw(p2)
dev.off()

## make row height same as BRCA

testheat<-draw(p1)
h <- ComplexHeatmap:::height(testheat)

h_inch <- convertY(h, "mm", valueOnly = TRUE)/nrow(basal.brca.a)

pdf(glue("/czlab/mleventh/TCGA_phase/female_x_combine/plots/UCEC_CN_high_Xireclust_all_subtype.pdf"),
    width=6.8957/2,height=2.381)
p1<-Heatmap(cn.ucec.a,
            name="X:autosome\ncopy ratio",
            row_split=condition.rows.ucec,
            row_title = NULL,
            row_gap = unit(1, "mm"),
            height = nrow(cn.ucec.a) * unit(h_inch, "mm"),
            heatmap_legend_param = list(labels_gp = gpar(fontsize = 6),
                                        title_gp = gpar(fontsize = 6, fontface = "bold")),
            row_names_gp = gpar(fontsize = 6),
            column_names_gp = gpar(fontsize = 6),
            cluster_row_slices=FALSE,
            #breaks=breaks,
            #color=cols,
            #cluster_rows=merge.all,
            col=col_fun,
            #left_annotation = row_ha,
            show_row_names = FALSE,
            show_column_names=FALSE,
            column_names_rot = 60,
            cluster_columns = FALSE,
            use_raster=TRUE,raster_quality = 5)
p2<-Heatmap(cn.ucec.b,
            name="X:autosome\ncopy ratio",
            row_split=condition.rows.ucec,
            row_title = NULL,
            row_gap = unit(1, "mm"),
            height = nrow(cn.ucec.b) * unit(h_inch, "mm"),
            heatmap_legend_param = list(labels_gp = gpar(fontsize = 6),
                                        title_gp = gpar(fontsize = 6, fontface = "bold")),
            row_names_gp = gpar(fontsize = 6),
            column_names_gp = gpar(fontsize = 6),
            cluster_row_slices=FALSE,
            #left_annotation = row_ha,
            #breaks=breaks,
            #color=cols,
            #cluster_rows=merge.all,
            col=col_fun,
            show_row_names = FALSE,
            show_column_names=FALSE,
            column_names_rot = 60,
            cluster_columns = FALSE,
            use_raster=TRUE,raster_quality = 5)
draw(p1+p2)
dev.off()

## test enrichment for Xi loss in basal
x<-nrow(condition.df[
  condition.df$sample%in%rownames(basal.brca.a)&
    condition.df$gain_status%in%c("Xi CN")])
m<-nrow(condition.df[condition.df$cohort%in%c("BRCA")&
                       condition.df$gain_status%in%c("Xi CN")])
n<-nrow(condition.df[condition.df$cohort%in%c("BRCA")])
k<-nrow(condition.df[condition.df$sample%in%rownames(basal.brca.a)])
hypergeom_test(x,m,n,k)

## test enrichment for Xi loss in CN high
x<-nrow(condition.df[
  condition.df$sample%in%rownames(cn.ucec.a)&
    condition.df$gain_status%in%c("Xi CN")])
m<-nrow(condition.df[condition.df$cohort%in%c("UCEC")&
                       condition.df$gain_status%in%c("Xi CN")])
n<-nrow(condition.df[condition.df$cohort%in%c("UCEC")])
k<-nrow(condition.df[condition.df$sample%in%rownames(cn.ucec.a)])
hypergeom_test(x,m,n,k)