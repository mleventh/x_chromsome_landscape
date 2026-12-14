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
                default='CRC'),
    make_option(c("-g", "--sex"), type="character",
                help="sex",
                default='male'))))

cohort.list<-option_list$cohort
sex<-option_list$sex

sexes<-c("male")
par.start<-2781479
par.max<-56887903

participants<-dir("TCGA_terra_metadata/",pattern="participant.tsv")
participant.tables<-data.table()

for(i in 1:length(participants)){
  tmp.part<-fread(paste0("TCGA_terra_metadata/",participants[i]))
  participant.tables<-rbind(tmp.part,participant.tables,
                            fill=TRUE)
}


hap.mean.dt<-list()
for(cohort in c(cohort.list)){
  print(cohort)
  
  ov.pur.ploid<-fread(glue(
    "TCGA_terra_metadata/{cohort}.tsv"))
  
  if(c("abs2_manual_review_ploidy")%in%colnames(ov.pur.ploid)){
    ov.pur.ploid$abs2_ploidy_WGS<-as.numeric(ov.pur.ploid$abs2_manual_review_ploidy)
    ov.pur.ploid$abs2_purity_WGS<-as.numeric(ov.pur.ploid$abs2_manual_review_purity)
  }
  
  ov.pur.ploid<-ov.pur.ploid[!duplicated(ov.pur.ploid$tumor_submitter_id)]
  
  readcov.dir<-dir(paste0(
    cohort,"/read_counts/"))
  sample.ids<-gsub("\\.tsv","",readcov.dir)
  
  readcov.dir.male<-readcov.dir[gsub("-[0-9A-Z]+$","",sample.ids)%in%
                                  participant.tables$submitter_id[
                                    participant.tables$gender%in%c("male")]]
  sample.ids.male<-sample.ids[gsub("-[0-9A-Z]+$","",sample.ids)%in%
                                participant.tables$submitter_id[
                                  participant.tables$gender%in%c("male")]]
  
  for(i in 1:length(readcov.dir.male)){
    
    if(!sample.ids.male[i]%in%ov.pur.ploid$tumor_submitter_id&
       !(is.na(ov.pur.ploid$abs2_ploidy_WGS[
         ov.pur.ploid$tumor_submitter_id%in%sample.ids.male[i]
       ])|is.na(ov.pur.ploid$abs2_purity_WGS[
         ov.pur.ploid$tumor_submitter_id%in%sample.ids.male[i]
       ]))){
      next
    }
    
    tmp.pur<-ov.pur.ploid$abs2_purity_WGS[ov.pur.ploid$tumor_submitter_id%in%
                                            sample.ids.male[i]]
    tmp.ploid<-ov.pur.ploid$abs2_ploidy_WGS[ov.pur.ploid$tumor_submitter_id%in%
                                            sample.ids.male[i]]
    print(readcov.dir.male[i])
    
    if(file.exists(paste0(cohort,"/AD_corrected_read_counts/",
                          gsub("\\.tsv","_AD_corrected_read_counts.txt",
                               readcov.dir.male[i])))){
    phasedat<-fread(paste0(cohort,"/AD_corrected_read_counts/",
                             gsub("\\.tsv","_AD_corrected_read_counts.txt",
                                  readcov.dir.male[i])))
    }else{next}
    
    segcompile<-fread(paste0(cohort,"/read_counts/",
                                 readcov.dir.male[i]))
    colnames(segcompile)<-c("chr","start","end","counts")
    
    #use CNY file to determine where coverage ends
    if(file.exists(paste0(cohort,"/segfiles/CNY/",
                          readcov.dir.male[i]))){
      cny.res<-fread(paste0(cohort,"/segfiles/CNY/",
                   readcov.dir.male[i]))
    }else{next}
    y.chrom.bound<-max(cny.res$end[cny.res$chrom%in%c("24")],na.rm=TRUE)
    
    segcompile$bin<-floor(segcompile$end/1e5)
    
    segcompile[,"coord_max":=max(end),by=c("chr")]
    segcompile[,"counts_100kb":=sum(counts),by=c("chr","bin")]
    
    segcompile.100<-segcompile[(segcompile$end%%1e5==0|
                                  segcompile$end==segcompile$coord_max)&
                                 !(segcompile$chr%in%c("chrY")&
                                     segcompile$end>y.chrom.bound)]
    
    totalrc<-sum(segcompile.100$counts_100kb)
    copy.ratio<-segcompile.100$counts_100kb/totalrc
    copy.ratio<-copy.ratio/median(copy.ratio)
    copy.ratio[copy.ratio==0]<-0.000000001
    copy.ratio<-log2(copy.ratio)
    normalized_coverage<-2**copy.ratio
    
    segcompile.100$normalized_coverage<-normalized_coverage
    
    segcompile.sub<-segcompile.100[segcompile.100$chr%in%c("chrY"),]
    
    chr.arms<-fread("references/ChrArms.txt")
    
    p.bound<-chr.arms[grep("q",chr.arms$label),c("label","left"),
                      with=FALSE]
    p.bound$chr<-gsub("q","",p.bound$label)
    
    segcompile.merge<-merge(segcompile.sub,p.bound[,c("chr","left"),
                                                   with=FALSE],by=c("chr"),
                            all.x=TRUE)
    segcompile.merge<-segcompile.merge[segcompile.merge$start>par.start&
                                         segcompile.merge$end<par.max]
    segcompile.merge$chr_arm<-paste0(
        segcompile.merge$chr,"p")
    segcompile.merge$chr_arm[
      which(segcompile.merge$start>=segcompile.merge$left)]<-paste0(segcompile.merge$chr[
        which(segcompile.merge$start>=segcompile.merge$left)],"q")
    
    norm.factor<-unique((
      phasedat$normalized_coverage[
        !phasedat$CONTIG%in%c("chrX","chrY")]*phasedat$phased_AF[
          !phasedat$CONTIG%in%c("chrX","chrY")])/phasedat$A[
            !phasedat$CONTIG%in%c("chrX","chrY")])
    norm.factor<-norm.factor[!is.na(norm.factor)&!duplicated(norm.factor)]
    
    
    segcompile.merge$A_corr<-unlist((
      segcompile.merge$normalized_coverage/norm.factor[1])*(
      0.5*tmp.ploid+(1/tmp.pur)-1)-(1/tmp.pur)+1)
    
    segcompile.merge[,"haplotype_mean":=median(A_corr,na.rm=TRUE),by=c("chr_arm")]
    
    hap.mean.tmp<-segcompile.merge[!duplicated(segcompile.merge[,
                                                               c("chr_arm"),
                                                               with=FALSE]),]
    hap.mean.tmp$sample_id<-gsub("\\.tsv","",readcov.dir.male[i])
    hap.mean.tmp$haplotype<-"A"
    
    hap.mean.dt[[length(hap.mean.dt)+1]]<-hap.mean.tmp[,c("chr_arm","sample_id",
                                                          "haplotype","haplotype_mean"),
                                                       with=FALSE]
  }
}

hap.mean.dt.combine <- do.call("rbind", hap.mean.dt)

dir.create("X_chrom_deseq/")
write.table(hap.mean.dt.combine[,c("chr_arm","sample_id","haplotype","haplotype_mean"),
                        with=FALSE],paste0(
        "X_chrom_deseq/r",cohort.list,"/median_CNY_by_sample_chr_arm_norm.txt"),
            sep='\t',quote=F,row.names=F)
