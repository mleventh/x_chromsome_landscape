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

option_list <- parse_args(OptionParser(
  usage = "%prog [options] callstat indir outdir",
  description="filter callstat file to hets",option_list=list(
    make_option(c("-v", "--verbose"), action="store_true", default=TRUE,
                help="Print extra output [default]"),
    make_option(c("-q", "--quietly"), action="store_false",
                dest="verbose", help="Print little output"),
    make_option(c("-c", "--cohort"), type="character", 
                help="cohort",
                default='CRC'),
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

for(cohort in c(cohort)){
  
  ## molecular annotations
  ellrott.anno<-fread("TCGA_subtypes/ellrott_molecular_subtypes_annotated.txt")
  sv.anno<-fread("TCGA_subtypes/Sanchez_vega_subtypes.txt")
  
  if(sex%in%c("female")){
    segcompile<-fread(glue(
      "/czlab/mleventh/TCGA_phase/{cohort}/AS_CN_analyze/review/all_allele_frac.txt"))
    segcompile$haplotype<-segcompile$haploytpe
  }else if(sex%in%c("male")){
    segcompile<-fread(glue(
      "/czlab/mleventh/TCGA_phase/{cohort}/AS_CN_analyze/review/all_male_allele_frac.txt"))
    segcompile<-segcompile[!segcompile$chr%in%c("Xi"),]
  }
  
  ## change resolution to 100kb
  segcompile$CN[segcompile$CN<0]<-0
  segcompile$bin<-floor(segcompile$end/1e5)
  
  segcompile[,"coord_max":=max(end),by=c("sample_id","chr")]
  segcompile[,"CN_100kb":=median(CN,na.rm=TRUE),by=c("sample_id","chr","bin")]
  
  segcompile.sub<-segcompile[segcompile$end%%1e5==0|
                               segcompile$end==segcompile$coord_max,]
  segcompile.sub$haplotype[segcompile.sub$chr%in%c("Xi","Xa")]<-"A"
  
  # segcompile.sub[,"haplotype_mean":=median(CN_100kb,na.rm=TRUE),by=c("chr","haplotype",
  #                                                          "sample_id")]
  # segcompile.sub[,"total_cn":=sum(CN_100kb,na.rm=TRUE),by=c("chr",
  #                                                 "sample_id","start",
  #                                                 "end")]
  # segcompile.sub[,"total_mean":=median(total_cn,na.rm=TRUE),by=c("chr",
  #                                                            "sample_id")]
  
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
  
  if(sex%in%c("female")){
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
    
    ## now instead, plot the distribution of copy number on Xa
    #
    # # in.mat.plot.b<-in.mat.plot.b/seg.mean.ord$V1
    #
    breaks<-c(seq(0,1,length.out=ceiling(51/2)+1),
              seq(1,2,
                  length.out=floor(51/2)))
    
    # breaks<-c(seq(0,1,length.out=ceiling(51/2)+1),
    #           seq(1,max(in.mat.plot.a[
    #             rownames(in.mat.plot.a)%in%melt.amp.nodup$variable
    #           ],na.rm=TRUE),
    #               length.out=floor(51/2)))
    
    # if(cohort%in%c("PCPG","LIHC")){
    # col_fun <- colorRamp2(c(seq(0,1,length.out=ceiling(51/2)+1),
    #                        seq(1,2,
    #                            length.out=floor(51/2))),
    #                      c(colorRampPalette(c("blue","white","red"))(52)[1:26],
    #                        "#bdbdbd","#bdbdbd",
    #                        colorRampPalette(c("blue","white","red"))(52)[29:52]))
    # }else{
    #   col_fun <- colorRamp2(c(seq(0,1,length.out=ceiling(51/2)+1),
    #                           seq(1,2,
    #                               length.out=floor(51/2))),
    #                         c(colorRampPalette(c("blue","white","red"))(52)))
    # }
    
    col_fun <- colorRamp2(c(seq(0,1,length.out=ceiling(51/2)+1),
                            seq(1,2,
                                length.out=floor(51/2))),
                          c(colorRampPalette(c("blue","white","red"))(52)))
    
    
    # col_fun = colorRamp2(c(seq(0,1,length.out=ceiling(51/2)+1),
    #                        seq(1,max(in.mat.plot.a[
    #                          rownames(in.mat.plot.a)%in%melt.amp.nodup$variable
    #                        ],na.rm=TRUE),
    #                            length.out=floor(51/2))),
    #                      colorRampPalette(c("blue","white","red"))(52))
    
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
    
    if(length(which(rownames(in.mat.plot.a)%in%wgd.tumors))==1){
      in.mat.plot.a.wgd<-t(data.matrix(in.mat.plot.a[rownames(in.mat.plot.a)%in%
                                                       wgd.tumors,]))
    }else{
      in.mat.plot.a.wgd<-in.mat.plot.a[rownames(in.mat.plot.a)%in%wgd.tumors,]
    }
    
    if(nrow(in.mat.plot.a.wgd)>0){
    mean.wgd.mat<-as.data.table(t(in.mat.plot.a.wgd))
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
    
    mat.a.wgd.gain<-in.mat.plot.a.wgd[
      rownames(in.mat.plot.a.wgd)%in%names(gain.rows[gain.rows]),]
    mat.a.wgd.non<-in.mat.plot.a.wgd[
      rownames(in.mat.plot.a.wgd)%in%names(gain.rows[!gain.rows]),]
    # mean.wgd.mb.round<-round(mean.wgd.mb)
    # diffmat<-mean.wgd.mb.round[,lapply(.SD,diff)]
    in.mat.plot.a.nonwgd<-in.mat.plot.a[rownames(in.mat.plot.a)%in%non.wgd.tumors,]
    
    if(nrow(in.mat.plot.a.nonwgd)>0){
    mean.nonwgd.mat<-as.data.table(t(in.mat.plot.a.nonwgd))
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
    
    mat.a.nonwgd.gain<-in.mat.plot.a.nonwgd[
      rownames(in.mat.plot.a.nonwgd)%in%names(gain.rows.non[gain.rows.non]),]
    mat.a.nonwgd.non<-in.mat.plot.a.nonwgd[
      rownames(in.mat.plot.a.nonwgd)%in%names(gain.rows.non[!gain.rows.non]),]
    
    wgd.rows<-rep("no WGD",nrow(in.mat.plot.a))
    wgd.rows[rownames(in.mat.plot.a)%in%wgd.tumors]<-"WGD"
    
    xa.change<-rep("no Xa CN",nrow(in.mat.plot.a))
    xa.change[rownames(in.mat.plot.a)%in%rownames(mat.a.nonwgd.gain)|
                rownames(in.mat.plot.a)%in%rownames(mat.a.wgd.gain)]<-"Xa CN"
    
    
    # anno.df<-data.frame(wgd = wgd.rows,
    #                     xa_status = xa.change)
    # anno_col_fun = list(wgd = c("no WGD" = "#a6cee3",
    #                             "WGD" = "#1f78b4"),
    #                     xa_status=c("Xa CN" = "#fb9a99",
    #                           "no Xa CN"="#e31a1c"))
    
    ellrott.sub<-ellrott.anno[ellrott.anno$sample_id%in%
                    gsub("-[0-9A-Z]+$","",rownames(in.mat.plot.a))]
    ellrott.sub<-ellrott.sub[!is.na(ellrott.sub$Cluster_name),]
    
    if(cohort%in%c("STAD")){
      tmp.sub<-data.table(Labels="GEA_6",
                          sample_id="TCGA-MX-A5UJ",
                          Cluster_name="MSI_and_Non_CIMP_High")
      ellrott.sub<-rbind(tmp.sub,ellrott.sub)
    }
    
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
    
    sv.subtype<-gsub("_"," ",sv.sub.full$SUBTYPE)
    sv.subtype<-gsub("-"," ",sv.subtype)
    sv.subtype<-sv.subtype[match(gsub("[A-Z]$",
                                      "",rownames(in.mat.plot.a)),
                                      sv.sub.full$SAMPLE_BARCODE
                                 )]
    
    if(cohort%in%c("LIHC","OV_inocras","OV","ACC","BLCA",
                   "CHOL","KIRP","LUAD","LUSC",
                   "MESO","PAAD","PCPG","SKCM","THCA","THYM","UVM")){
      ## ellrott annos
      total.subtypes<-unique(c(unique(ellrott.anno$Cluster_name[
        ellrott.anno$sample_id%in%gsub("-[0-9A-Z]+$",
                                       "",ov.pur.ploid$tumor_submitter_id)
      ])))
      all.subs<-unique(c(el.subtype))
      all.subs<-all.subs[match(c("Not Applicable",unique(all.subs[
        !all.subs%in%c("Not Applicable")])[order(unique(all.subs[
          !all.subs%in%c("Not Applicable")]))]),
        all.subs)]
      subtype<-el.subtype
    }else{
      ## Sanchez-vega annos
      total.subtypes<-unique(c(unique(sv.anno$SUBTYPE[sv.anno$SAMPLE_BARCODE%in%
                                                        gsub("[A-Z]$","",
                                                             ov.pur.ploid$tumor_submitter_id)])))
      all.subs<-unique(c(sv.subtype))
      all.subs<-all.subs[match(c("Not Applicable",unique(all.subs[
        !all.subs%in%c("Not Applicable")])[order(unique(all.subs[
          !all.subs%in%c("Not Applicable")]))]),
        all.subs)]
      subtype<-sv.subtype
    }
    c25<-list()
    color.vec<-c()
    c25[["Not Applicable"]]<-"black"
    for(i in 1:length(total.subtypes)){
      c25[[gsub("_|-"," ",total.subtypes[i])]]<-gsub("_|-"," ",c25.vec[i+1])
    }
    
    for(i in 1:length(all.subs)){
      color.vec<-c(color.vec,c25[[all.subs[i]]])
      names(color.vec)[i]<-all.subs[i]
    }
    
    # anno.df<-data.frame(Subtype2025 = el.subtype,
    #                     Subtype2018 = sv.subtype)
    # anno_col_fun = list(Subtype2025 = color.vec[names(color.vec)%in%el.subtype],
    #                     Subtype2018=color.vec[names(color.vec)%in%sv.subtype])
    anno.df<-data.frame(Subtype = subtype)
    anno_col_fun = list(Subtype = color.vec)
    row_ha <- HeatmapAnnotation(df=anno.df,
                            col = anno_col_fun,which="row")
    #condition.rows<-c(rbind(wgd.rows,xa.change))
    condition.rows<-data.frame(factor(wgd.rows,levels=c("WGD","no WGD")),
                               factor(xa.change,levels=c("Xa CN",
                                                            "no Xa CN")))
    
    if(cohort%in%c("PCPG","LIHC")){
      in.mat.plot.a[is.na(in.mat.plot.a)]<-1
      in.mat.plot.b[is.na(in.mat.plot.b)]<-1
    }
    
    #split = data.frame(rep(c("A", "B"), 9), rep(c("C", "D"), each = 9))
    
    dir.create(glue("/czlab/mleventh/TCGA_phase/{cohort}/AS_CN_analyze/plots/pancan_subtype/review/raster/"))
    pdf(glue("/czlab/mleventh/TCGA_phase/{cohort}/AS_CN_analyze/plots/pancan_subtype/review/raster/{cohort}_summary_Xa_WGD_split.pdf"),
        width=9,height=5.56)
    p1<-Heatmap(in.mat.plot.a,
                name="X:autosome copy ratio",
            row_split=condition.rows,
            row_title = NULL,
            row_gap = unit(1, "mm"),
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
            use_raster=TRUE, raster_quality=5#, 
            #raster_by_magick=TRUE
            )
    draw(p1)
    dev.off()
    
    ## joint plot
    # if(!cohort%in%c("OV_inocras","CRC")){
    #   load(
    #     glue(
    #       '/tcga/open-access/gdc_data_portal/tcga_GENCODE_v36_Data/rna-seq/tcga_RNA-Seq_QUANT_RData/results/TCGA-{cohort}_TranscriptomeProfiling_GeneExpressionQuantification.RData'))
    #   tpm.ov.xist<-data@assays@data$tpm_unstrand[data@rowRanges$gene_name=="XIST",]
    #   names(tpm.ov.xist)<-data@colData$sample
    # }else if(cohort%in%c("OV_inocras")){
    #   load(
    #     glue(
    #       '/tcga/open-access/gdc_data_portal/tcga_GENCODE_v36_Data/rna-seq/tcga_RNA-Seq_QUANT_RData/results/TCGA-OV_TranscriptomeProfiling_GeneExpressionQuantification.RData'))
    #   tpm.ov.xist<-data@assays@data$tpm_unstrand[data@rowRanges$gene_name=="XIST",]
    #   names(tpm.ov.xist)<-data@colData$sample
    # }else if(cohort%in%c("CRC")){
    #   load(
    #     glue(
    #       '/tcga/open-access/gdc_data_portal/tcga_GENCODE_v36_Data/rna-seq/tcga_RNA-Seq_QUANT_RData/results/TCGA-COAD_TranscriptomeProfiling_GeneExpressionQuantification.RData'))
    #   tpm.ov.xist.colo<-data@assays@data$tpm_unstrand[data@rowRanges$gene_name=="XIST",]
    #   names(tpm.ov.xist.colo)<-data@colData$sample
    #   load(
    #     glue(
    #       '/tcga/open-access/gdc_data_portal/tcga_GENCODE_v36_Data/rna-seq/tcga_RNA-Seq_QUANT_RData/results/TCGA-READ_TranscriptomeProfiling_GeneExpressionQuantification.RData'))
    #   tpm.ov.xist.rect<-data@assays@data$tpm_unstrand[data@rowRanges$gene_name=="XIST",]
    #   names(tpm.ov.xist.rect)<-data@colData$sample
    #   
    #   tpm.ov.xist<-c(tpm.ov.xist.colo,tpm.ov.xist.rect)
    # }
    # tpm.ov<-data@assays@data$tpm_unstrand
    # colnames(tpm.ov)<-data@colData$sample
    # rownames(tpm.ov)<-data@rowRanges$gene_name
    
    # pancan.rna<-fread("RNAseq_ref/EBPlusPlusAdjustPANCAN_IlluminaHiSeq_RNASeqV2.geneExp.tsv")
    # pancan.rna$gene_name<-gsub("\\|[0-9]+","",pancan.rna$gene_id)
    # filter.pats<-fread("RNAseq_ref/RNA_subset.txt")
    # 
    # tpm.ov.xist<-pancan.rna[pancan.rna$gene_name%in%c("XIST"),
    #                                colnames(pancan.rna)%in%filter.pats$`Sample ID`|
    #                                  colnames(pancan.rna)%in%c("gene_name","gene_id"),
    #                                with=FALSE]
    # 
    # colnames(tpm.ov.xist)<-stringr::str_extract(colnames(tpm.ov.xist),
    #                                    "gene_id|gene_name|TCGA\\-[A-Z0-9]+\\-[0-9A-Z]+\\-[0-9A-Z]+|chr|start|end")
    
    pancan.rna<-fread("RNAseq_ref/tcga_RSEM_gene_tpm.gz")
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
    
    if(cohort%in%c("STAD")){
      tmp.sub<-data.table(Labels="GEA_6",
                          sample_id="TCGA-MX-A5UJ",
                          Cluster_name="MSI_and_Non_CIMP_High")
      ellrott.sub<-rbind(tmp.sub,ellrott.sub)
    }
    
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
    
    sv.subtype<-gsub("_"," ",sv.sub.full$SUBTYPE)
    sv.subtype<-gsub("-"," ",sv.subtype)
    sv.subtype<-sv.subtype[match(gsub("[A-Z]$",
                                      "",rownames(in.mat.plot.a)),
                                 sv.sub.full$SAMPLE_BARCODE
    )]
    
    # color.vec<-c()
    # 
    # all.subs<-unique(c(el.subtype,sv.subtype))
    # all.subs<-all.subs[match(c("Not Applicable",unique(all.subs[
    #   !all.subs%in%c("Not Applicable")])),
    #   all.subs)]
    # 
    # for(i in 1:length(all.subs)){
    #   color.vec<-c(color.vec,c25[i])
    #   names(color.vec)[i]<-all.subs[i]
    # }
    
    if(cohort%in%c("LIHC","OV_inocras","OV","ACC","BLCA",
                   "CHOL","KIRP","LUAD","LUSC",
                   "MESO","PAAD","PCPG","SKCM","THCA","THYM","UVM")){
      ## ellrott annos
      total.subtypes<-unique(c(unique(ellrott.anno$Cluster_name[
        ellrott.anno$sample_id%in%gsub("-[0-9A-Z]+$",
                                       "",ov.pur.ploid$tumor_submitter_id)
      ])))
      all.subs<-unique(c(el.subtype))
      all.subs<-all.subs[match(c("Not Applicable",unique(all.subs[
        !all.subs%in%c("Not Applicable")])[order(unique(all.subs[
          !all.subs%in%c("Not Applicable")]))]),
        all.subs)]
      subtype<-el.subtype
    }else{
      ## Sanchez-vega annos
      total.subtypes<-unique(c(unique(sv.anno$SUBTYPE[sv.anno$SAMPLE_BARCODE%in%
                                                        gsub("[A-Z]$","",
                                                             ov.pur.ploid$tumor_submitter_id)])))
      all.subs<-unique(c(sv.subtype))
      all.subs<-all.subs[match(c("Not Applicable",unique(all.subs[
        !all.subs%in%c("Not Applicable")])[order(unique(all.subs[
          !all.subs%in%c("Not Applicable")]))]),
        all.subs)]
      subtype<-sv.subtype
    }
    
    
    c25<-list()
    color.vec<-c()
    c25[["Not Applicable"]]<-"black"
    for(i in 1:length(total.subtypes)){
      c25[[gsub("_|-"," ",total.subtypes[i])]]<-gsub("_|-"," ",c25.vec[i+1])
    }
    
    for(i in 1:length(all.subs)){
      color.vec<-c(color.vec,c25[[all.subs[i]]])
      names(color.vec)[i]<-all.subs[i]
    }
    
    # anno.df<-data.frame(Subtype2025 = el.subtype,
    #                     Subtype2018 = sv.subtype)
    # anno_col_fun = list(Subtype2025 = color.vec[names(color.vec)%in%el.subtype],
    #                     Subtype2018=color.vec[names(color.vec)%in%sv.subtype])
    anno.df<-data.frame(Subtype = subtype,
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
                                col = anno_col_fun,which="row")
    #condition.rows<-c(rbind(wgd.rows,xa.change))
    condition.rows<-data.frame(factor(wgd.rows,levels=c("WGD","no WGD")),
                               factor(xa.change,levels=c("Xa CN",
                                                         "no Xa CN")))
    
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
    
    dir.create(glue("/czlab/mleventh/TCGA_phase/{cohort}/AS_CN_analyze/plots/pancan_subtype/review/raster"))
    pdf(glue("/czlab/mleventh/TCGA_phase/{cohort}/AS_CN_analyze/plots/pancan_subtype/review/raster/{cohort}_summary_Xa_Xi_WGD_split.pdf"),
        width=9,height=5.56)
    p1<-Heatmap(in.mat.plot.a,
                name="X:autosome copy ratio",
                row_split=condition.rows,
                row_title = NULL,
                row_gap = unit(1, "mm"),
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
    p2<-Heatmap(in.mat.plot.b,
                name="X:autosome copy ratio",
                row_split=condition.rows,
                row_title = NULL,
                row_gap = unit(1, "mm"),
                cluster_row_slices=FALSE,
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
    
    ## repeat for Xi, but just split for WGD
    if(length(which(rownames(in.mat.plot.b)%in%wgd.tumors))==1){
      in.mat.plot.b.wgd<-t(data.matrix(in.mat.plot.a[rownames(in.mat.plot.b)%in%
                                                       wgd.tumors,]))
    }else{
      in.mat.plot.b.wgd<-in.mat.plot.b[rownames(in.mat.plot.b)%in%wgd.tumors,]
    }
    
    #in.mat.plot.b.wgd<-in.mat.plot.b[rownames(in.mat.plot.b)%in%wgd.tumors,]
    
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

    mat.b.wgd.gain<-in.mat.plot.b.wgd[
      rownames(in.mat.plot.b.wgd)%in%names(gain.rows[gain.rows]),]
    mat.b.wgd.non<-in.mat.plot.b.wgd[
      rownames(in.mat.plot.b.wgd)%in%names(gain.rows[!gain.rows]),]
    mean.wgd.mb.round<-round(mean.wgd.mb)
    diffmat<-mean.wgd.mb.round[,lapply(.SD,diff)]
    in.mat.plot.b.nonwgd<-in.mat.plot.b[rownames(in.mat.plot.b)%in%non.wgd.tumors,]

    if(nrow(in.mat.plot.b.nonwgd)>0){
    mean.nonwgd.mat<-as.data.table(t(in.mat.plot.b.nonwgd))
    rollmeans.nonwgd<-mean.nonwgd.mat[,lapply(.SD,frollmean,10,align="right",
                                              na.rm=TRUE)]
    mean.nonwgd.mb<-rollmeans.nonwgd[c(seq(10,nrow(mean.nonwgd.mat),by=10),
                                      nrow(mean.nonwgd.mat))]
    gain.rows.non<-mean.nonwgd.mb[,apply(.SD, 2, function(x) any(x > gain.thresh|
                                                                   x< loss.thresh))]
    gain.rows.non[is.na(gain.rows.non)]<-FALSE
    
    }else{
      gain.rows.non<-c(FALSE)
      names(gain.rows.non)<-""
    }

    mat.b.nonwgd.gain<-in.mat.plot.b.nonwgd[
      rownames(in.mat.plot.b.nonwgd)%in%names(gain.rows.non[gain.rows.non]),]
    mat.b.nonwgd.non<-in.mat.plot.b.nonwgd[
      rownames(in.mat.plot.b.nonwgd)%in%names(gain.rows.non[!gain.rows.non]),]
    
    wgd.rows<-rep("no WGD",nrow(in.mat.plot.b))
    wgd.rows[rownames(in.mat.plot.b)%in%wgd.tumors]<-"WGD"
    
    xa.change<-rep("no Xi CN",nrow(in.mat.plot.b))
    xa.change[rownames(in.mat.plot.b)%in%rownames(mat.b.nonwgd.gain)|
                rownames(in.mat.plot.b)%in%rownames(mat.b.wgd.gain)]<-"Xi CN"
    
    ellrott.sub<-ellrott.anno[ellrott.anno$sample_id%in%
                                gsub("-[0-9A-Z]+$","",rownames(in.mat.plot.a))]
    ellrott.sub<-ellrott.sub[!is.na(ellrott.sub$Cluster_name),]
    
    if(cohort%in%c("STAD")){
      tmp.sub<-data.table(Labels="GEA_6",
                          sample_id="TCGA-MX-A5UJ",
                          Cluster_name="MSI_and_Non_CIMP_High")
      ellrott.sub<-rbind(tmp.sub,ellrott.sub)
    }
    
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
    
    sv.subtype<-gsub("_"," ",sv.sub.full$SUBTYPE)
    sv.subtype<-gsub("-"," ",sv.subtype)
    sv.subtype<-sv.subtype[match(gsub("[A-Z]$",
                                      "",rownames(in.mat.plot.a)),
                                 sv.sub.full$SAMPLE_BARCODE
    )]
    
    # color.vec<-c()
    # 
    # all.subs<-unique(c(el.subtype,sv.subtype))
    # all.subs<-all.subs[match(c("Not Applicable",unique(all.subs[
    #   !all.subs%in%c("Not Applicable")])),
    #   all.subs)]
    # 
    # for(i in 1:length(all.subs)){
    #   color.vec<-c(color.vec,c25[i])
    #   names(color.vec)[i]<-all.subs[i]
    # }
    
    if(cohort%in%c("LIHC","OV_inocras","OV","ACC","BLCA",
                   "CHOL","KIRP","LUAD","LUSC",
                   "MESO","PAAD","PCPG","SKCM","THCA","THYM","UVM")){
      ## ellrott annos
      total.subtypes<-unique(c(unique(ellrott.anno$Cluster_name[
        ellrott.anno$sample_id%in%gsub("-[0-9A-Z]+$",
                                       "",ov.pur.ploid$tumor_submitter_id)
      ])))
      all.subs<-unique(c(el.subtype))
      all.subs<-all.subs[match(c("Not Applicable",unique(all.subs[
        !all.subs%in%c("Not Applicable")])[order(unique(all.subs[
          !all.subs%in%c("Not Applicable")]))]),
        all.subs)]
      subtype<-el.subtype
    }else{
      ## Sanchez-vega annos
      total.subtypes<-unique(c(unique(sv.anno$SUBTYPE[sv.anno$SAMPLE_BARCODE%in%
                                 gsub("[A-Z]$","",
                                      ov.pur.ploid$tumor_submitter_id)])))
      all.subs<-unique(c(sv.subtype))
      all.subs<-all.subs[match(c("Not Applicable",unique(all.subs[
        !all.subs%in%c("Not Applicable")])[order(unique(all.subs[
          !all.subs%in%c("Not Applicable")]))]),
        all.subs)]
      subtype<-sv.subtype
    }
    
    
    c25<-list()
    color.vec<-c()
    c25[["Not Applicable"]]<-"black"
    for(i in 1:length(total.subtypes)){
      c25[[gsub("_|-"," ",total.subtypes[i])]]<-gsub("_|-"," ",c25.vec[i+1])
    }
    
    for(i in 1:length(all.subs)){
      color.vec<-c(color.vec,c25[[all.subs[i]]])
      names(color.vec)[i]<-all.subs[i]
    }
    
    # anno.df<-data.frame(Subtype2025 = el.subtype,
    #                     Subtype2018 = sv.subtype)
    # anno_col_fun = list(Subtype2025 = color.vec[names(color.vec)%in%el.subtype],
    #                     Subtype2018=color.vec[names(color.vec)%in%sv.subtype])
    anno.df<-data.frame(Subtype = subtype)
    anno_col_fun = list(Subtype = color.vec)
    row_ha <- HeatmapAnnotation(df=anno.df,
                                col = anno_col_fun,which="row")
    #condition.rows<-c(rbind(wgd.rows,xa.change))
    condition.rows<-data.frame(factor(wgd.rows,levels=c("WGD","no WGD")),
                               factor(xa.change,levels=c("Xa CN",
                                                         "no Xa CN")))
    
    # condition.rows<-c(rbind(wgd.rows,xa.change))
    condition.rows<-data.frame(factor(wgd.rows,levels=c("WGD","no WGD")),
                               factor(xa.change,levels=c("Xi CN",
                                                         "no Xi CN")))
    
    #condition.rows<-data.frame(factor(wgd.rows,levels=c("WGD","no WGD")))
    
    #split = data.frame(rep(c("A", "B"), 9), rep(c("C", "D"), each = 9))
    
    pdf(glue("/czlab/mleventh/TCGA_phase/{cohort}/AS_CN_analyze/plots/pancan_subtype/review/raster/{cohort}_summary_Xi_WGD_split.pdf"),
        width=9,height=5.56)
    p1<-Heatmap(in.mat.plot.b,
                name="X:autosome copy ratio",
                row_split=condition.rows,
                row_title = NULL,
                row_gap = unit(1, "mm"),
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
                use_raster=TRUE,raster_quality=5)
    draw(p1)
    dev.off()
    
  }else if(sex%in%c("male")){
    in.mat.a<-fread(glue("/czlab/mleventh/TCGA_phase/{cohort}/AS_CN_analyze/review/Xa_allele_frac_male.txt"))
    
    #remove PAR
    in.mat.a<-in.mat.a[in.mat.a$start>=2781479&in.mat.a$end<=155701383&
               in.mat.a$end>=2781479&in.mat.a$start<=155701383,]
    sampcols<-colnames(in.mat.a[,4:ncol(in.mat.a),with=FALSE])
    in.mat.a$bin<-floor(in.mat.a$end/1e5)
    in.mat.a.100kb<-in.mat.a[, lapply(.SD,median,na.rm=TRUE), by = bin,
                             .SDcols=sampcols]
    
    in.mat.plot.a<-data.matrix(t(in.mat.a.100kb[,
                                                colnames(in.mat.a.100kb)%in%segcompile.merge$sample_id,
                                                with=FALSE]))
    # in.mat.plot.a<-data.matrix(t(in.mat.a[,
    #                                       colnames(in.mat.a)%in%segcompile$sample_id,
    #                                       with=FALSE]))
    
    norm.factor<-segcompile.merge[!grepl("X|PAR",segcompile.merge$chr),
                                  median(haplotype_mean,na.rm=TRUE),by=c("sample_id")]
    
    norm.factor.sub<-norm.factor[norm.factor$sample_id%in%rownames(in.mat.plot.a)]
    norm.factor.sub.match<-norm.factor.sub[match(rownames(in.mat.plot.a),
                                                 norm.factor.sub$sample_id)]
    in.mat.plot.a<-in.mat.plot.a/norm.factor.sub.match$V1
    
    ## now instead, plot the distribution of copy number on Xa
    #
    # # in.mat.plot.b<-in.mat.plot.b/seg.mean.ord$V1
    #
    breaks<-c(seq(0,1,length.out=ceiling(51/2)+1),
              seq(1,2,
                  length.out=floor(51/2)))
    
    # breaks<-c(seq(0,1,length.out=ceiling(51/2)+1),
    #           seq(1,max(in.mat.plot.a[
    #             rownames(in.mat.plot.a)%in%melt.amp.nodup$variable
    #           ],na.rm=TRUE),
    #               length.out=floor(51/2)))
    
    col_fun = colorRamp2(c(seq(0,1,length.out=ceiling(51/2)+1),
                           seq(1,2,
                               length.out=floor(51/2))),
                         colorRampPalette(c("blue","white","red"))(52))
    # col_fun = colorRamp2(c(seq(0,1,length.out=ceiling(51/2)+1),
    #                        seq(1,max(in.mat.plot.a[
    #                          rownames(in.mat.plot.a)%in%melt.amp.nodup$variable
    #                        ],na.rm=TRUE),
    #                            length.out=floor(51/2))),
    #                      colorRampPalette(c("blue","white","red"))(52))
    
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
    
    na.bins<-c()
    for(i in 1:ncol(in.mat.plot.a)){
      if(perc.true(in.mat.plot.a[,i]<=0.5,0.75)){
        na.bins<-c(na.bins,i)
      }
    }
    
    if(length(na.bins)>0){
      in.mat.plot.a[,na.bins]<-NA
    }
    in.mat.plot.a.wgd<-in.mat.plot.a[rownames(in.mat.plot.a)%in%wgd.tumors,]
    mean.wgd.mat<-as.data.table(t(in.mat.plot.a.wgd))
    
    rollmeans.wgd<-mean.wgd.mat[,lapply(.SD,frollmean,10,align="right",
                                        na.rm=TRUE)]
    mean.wgd.mb<-rollmeans.wgd[c(seq(10,nrow(mean.wgd.mat),by=10),
                                nrow(mean.wgd.mat))]
    gain.rows<-mean.wgd.mb[,apply(.SD, 2, function(x) any(x > gain.thresh|
                                                            x<loss.thresh))]
    gain.rows[is.na(gain.rows)]<-FALSE
    
    # loss.rows<-mean.wgd.mb[,apply(.SD, 2, function(x) any(x<loss.thresh))]
    # loss.rows[is.na(loss.rows)]<-FALSE
    
    mat.a.wgd.gain<-in.mat.plot.a.wgd[
      rownames(in.mat.plot.a.wgd)%in%names(gain.rows[gain.rows]),]
    mat.a.wgd.non<-in.mat.plot.a.wgd[
      rownames(in.mat.plot.a.wgd)%in%names(gain.rows[!gain.rows]),]
    # mean.wgd.mb.round<-round(mean.wgd.mb)
    # diffmat<-mean.wgd.mb.round[,lapply(.SD,diff)]
    in.mat.plot.a.nonwgd<-in.mat.plot.a[rownames(in.mat.plot.a)%in%non.wgd.tumors,]
    
    mean.nonwgd.mat<-as.data.table(t(in.mat.plot.a.nonwgd))
    rollmeans.nonwgd<-mean.nonwgd.mat[,lapply(.SD,frollmean,10,align="right",
                                              na.rm=TRUE)]
    mean.nonwgd.mb<-rollmeans.nonwgd[c(seq(10,nrow(mean.nonwgd.mat),by=10),
                                      nrow(mean.nonwgd.mat))]
    gain.rows.non<-mean.nonwgd.mb[,apply(.SD, 2, function(x) any(x > gain.thresh|
                                                                   x<loss.thresh))]
    gain.rows.non[is.na(gain.rows.non)]<-FALSE
    
    mat.a.nonwgd.gain<-in.mat.plot.a.nonwgd[
      rownames(in.mat.plot.a.nonwgd)%in%names(gain.rows.non[gain.rows.non]),]
    mat.a.nonwgd.non<-in.mat.plot.a.nonwgd[
      rownames(in.mat.plot.a.nonwgd)%in%names(gain.rows.non[!gain.rows.non]),]
    
    wgd.rows<-rep("no WGD",nrow(in.mat.plot.a))
    wgd.rows[rownames(in.mat.plot.a)%in%wgd.tumors]<-"WGD"
    
    xa.change<-rep("no Xa CN",nrow(in.mat.plot.a))
    xa.change[rownames(in.mat.plot.a)%in%rownames(mat.a.nonwgd.gain)|
                rownames(in.mat.plot.a)%in%rownames(mat.a.wgd.gain)]<-"Xa CN"
    
    #in.mat.plot.a.sort<-in.mat.plot.a[c(Northeast, Midwest, South, West),]
    
    ellrott.sub<-ellrott.anno[ellrott.anno$sample_id%in%
                                gsub("-[0-9A-Z]+$","",rownames(in.mat.plot.a))]
    ellrott.missing<-data.table(Labels="Not_Applicable",
                                sample_id=gsub("-[0-9A-Z]+$","",
                                               rownames(in.mat.plot.a)[
                                                 !gsub("-[0-9A-Z]+$","",
                                               rownames(in.mat.plot.a))%in%ellrott.sub$sample_id
                                               ]),
                                Cluster_name="Not_Applicable")
    
    if(cohort%in%c("TGCT")){
      tmp.missing<-data.table(Labels="Not_Applicable",
                              sample_id=c("TCGA-2G-AAFG","TCGA-2G-AAGI",
                                          "TCGA-2G-AAGY"),
                              Cluster_name=c("seminoma","non seminoma",
                                             "non seminoma"))
      ellrott.sub<-rbind(ellrott.sub,tmp.missing)
    }else if(cohort%in%c("SKCM")){
      tmp.missing<-data.table(Labels="Not_Applicable",
                              sample_id=c("TCGA-D3-A1QA"),
                              Cluster_name=c("BRAF_hotspot"))
      ellrott.sub<-rbind(ellrott.sub,tmp.missing)
    }
    ellrott.sub.full<-rbind(ellrott.sub,ellrott.missing)
    
    sv.sub<-sv.anno[sv.anno$SAMPLE_BARCODE%in%
                      gsub("[A-Z]$","",rownames(in.mat.plot.a))]
    sv.sub<-sv.sub[!is.na(sv.sub$SUBTYPE),]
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
                                 ellrott.sub.full$sample_id)]
    
    sv.subtype<-gsub("_"," ",sv.sub.full$SUBTYPE)
    sv.subtype<-gsub("-"," ",sv.subtype)
    sv.subtype<-sv.subtype[match(gsub("[A-Z]$",
                                      "",rownames(in.mat.plot.a)),
                                 sv.sub.full$SAMPLE_BARCODE)]
    
    # color.vec<-c()
    # 
    # all.subs<-unique(c(el.subtype,sv.subtype))
    # all.subs<-all.subs[match(c("Not Applicable",unique(all.subs[
    #   !all.subs%in%c("Not Applicable")])),
    #   all.subs)]
    # 
    # for(i in 1:length(all.subs)){
    #   color.vec<-c(color.vec,c25[i])
    #   names(color.vec)[i]<-all.subs[i]
    # }
    
    if(cohort%in%c("LIHC","OV_inocras","OV","ACC","BLCA",
                   "CHOL","KIRP","LUAD","LUSC",
                   "MESO","PAAD","PCPG","SKCM","THCA","THYM","UVM","PRAD")){
      ## ellrott annos
      total.subtypes<-unique(c(unique(ellrott.anno$Cluster_name[
        ellrott.anno$sample_id%in%gsub("-[0-9A-Z]+$",
                                       "",ov.pur.ploid$tumor_submitter_id)
      ])))
      all.subs<-unique(c(el.subtype))
      all.subs<-all.subs[match(c("Not Applicable",unique(all.subs[
        !all.subs%in%c("Not Applicable")])[order(unique(all.subs[
          !all.subs%in%c("Not Applicable")]))]),
        all.subs)]
      subtype<-el.subtype
    }else{
      ## Sanchez-vega annos
      total.subtypes<-unique(c(unique(sv.anno$SUBTYPE[sv.anno$SAMPLE_BARCODE%in%
                                                        gsub("[A-Z]$","",
                                                             ov.pur.ploid$tumor_submitter_id)])))
      all.subs<-unique(c(sv.subtype))
      all.subs<-all.subs[match(c("Not Applicable",unique(all.subs[
        !all.subs%in%c("Not Applicable")])[order(unique(all.subs[
          !all.subs%in%c("Not Applicable")]))]),
        all.subs)]
      subtype<-sv.subtype
    }
    
    
    c25<-list()
    color.vec<-c()
    c25[["Not Applicable"]]<-"black"
    for(i in 1:length(total.subtypes)){
      c25[[gsub("_|-"," ",total.subtypes[i])]]<-gsub("_|-"," ",c25.vec[i+1])
    }
    
    for(i in 1:length(all.subs)){
      color.vec<-c(color.vec,c25[[all.subs[i]]])
      names(color.vec)[i]<-all.subs[i]
    }
    
    # anno.df<-data.frame(Subtype2025 = el.subtype,
    #                     Subtype2018 = sv.subtype)
    # anno_col_fun = list(Subtype2025 = color.vec[names(color.vec)%in%el.subtype],
    #                     Subtype2018=color.vec[names(color.vec)%in%sv.subtype])
    anno.df<-data.frame(Subtype = subtype)
    anno_col_fun = list(Subtype = color.vec)
    row_ha <- HeatmapAnnotation(df=anno.df,
                                col = anno_col_fun,which="row")
    
    #condition.rows<-c(rbind(wgd.rows,xa.change))
    condition.rows<-data.frame(factor(wgd.rows,levels=c("WGD","no WGD")),
                               factor(xa.change,levels=c("Xa CN",
                                                         "no Xa CN")))
    
    #split = data.frame(rep(c("A", "B"), 9), rep(c("C", "D"), each = 9))
    
    dir.create(glue("/czlab/mleventh/TCGA_phase/{cohort}/AS_CN_analyze/plots/pancan_subtype/review/raster/"))
    pdf(glue("/czlab/mleventh/TCGA_phase/{cohort}/AS_CN_analyze/plots/pancan_subtype/review/raster/{cohort}_summary_Xa_WGD_split_male.pdf"),
        width=9,height=5.56)
    p1<-Heatmap(in.mat.plot.a,
                name="X:autosome copy ratio",
                row_split=condition.rows,
                row_title = NULL,
                row_gap = unit(1, "mm"),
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
                use_raster=TRUE,raster_quality=5)
    draw(p1)
    dev.off()
  }
}