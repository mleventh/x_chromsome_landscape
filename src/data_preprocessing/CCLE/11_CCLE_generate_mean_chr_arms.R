library(data.table)
library(glue)
library(optparse)

option_list <- parse_args(OptionParser(
  usage = "%prog [options] callstat indir outdir",
  description="filter callstat file to hets",option_list=list(
    make_option(c("-v", "--verbose"), action="store_true", default=TRUE,
                help="Print extra output [default]"),
    make_option(c("-q", "--quietly"), action="store_false",
                dest="verbose", help="Print little output"),
    make_option(c("-c", "--cohort"), type="character", 
                help="cohort",
                default='CCLE_phase'),
    make_option(c("-g", "--sex"), type="character", 
                help="sex",
                default='female'))))

cohort<-option_list$cohort
sex<-option_list$sex

sexes<-c(sex)

for(sex in sexes){
  print(sex)
  for(cohort in c(cohort)){
    print(cohort)
    if(sex%in%c("female")){
      if(file.exists(glue(
        "{cohort}/AS_CN_analyze/all_allele_frac.txt"))){
        segcompile<-fread(glue(
          "{cohort}/AS_CN_analyze/all_allele_frac.txt"))
        segcompile$haplotype<-segcompile$haploytpe
      }else{
        next
      }
    }else if(sex%in%c("male")){
      if(file.exists(glue(
        "{cohort}/AS_CN_analyze/all_male_allele_frac.txt"))){
        segcompile<-fread(glue(
          "{cohort}/AS_CN_analyze/all_male_allele_frac.txt"))
        segcompile<-segcompile[!segcompile$chr%in%c("Xi"),]
      }else{
        next
      }
    }
    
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
    chr.arms<-fread("references/ChrArms.txt")
    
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
    
    hap.mean.dt<-segcompile.merge[!duplicated(segcompile.merge[,
                                                               c("chr_arm","sample_id","haplotype"),
                                                               with=FALSE]),]
    
    dir.create(paste0(cohort,
                      "/AS_CN_analyze/"))
    write.table(hap.mean.dt[,c("chr_arm","sample_id","haplotype","haplotype_mean"),
                            with=FALSE],paste0(cohort,
                                               "/AS_CN_analyze/median_CN_by_sample_chr_arm",
                                               sex,".txt"),
                sep='\t',quote=F,row.names=F)
  }
}