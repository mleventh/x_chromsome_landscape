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
                default='female'))))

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

hap.mean.dt<-data.table()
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
    cohort,"/AD_corrected_read_counts/"))
  sample.ids<-gsub("_AD_corrected_read_counts\\.txt","",readcov.dir)
  cny.name<-gsub("_AD_corrected_read_counts\\.txt","\\.tsv",readcov.dir)
  
  readcov.dir.male<-readcov.dir[gsub("-[0-9A-Z]+$","",sample.ids)%in%
                                  participant.tables$submitter_id[
                                    participant.tables$gender%in%c(sexes)]]
  sample.ids.male<-sample.ids[gsub("-[0-9A-Z]+$","",sample.ids)%in%
                                participant.tables$submitter_id[
                                  participant.tables$gender%in%c(sexes)]]
  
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
    
    segcompile<-fread(paste0(cohort,"/AD_corrected_read_counts/",
                                 readcov.dir.male[i]))
    seg.head<-fread(paste0(cohort,"/AD_corrected_read_counts/",
                           readcov.dir.male[i]),nrows=1)
    colnames(segcompile)<-colnames(seg.head)
    
    #use CNY file to determine where coverage ends
    if(sexes%in%c("male")&!cohort%in%c("BRCA")){
      if(file.exists(paste0(cohort,"/segfiles/CNY/",
                            cny.name[i]))){
        cny.res<-fread(paste0(cohort,"/segfiles/CNY/",
                              cny.name[i]))
      }else{next}
      PAR1.chrom.bound<-max(cny.res$end[cny.res$chrom%in%c("25")],na.rm=TRUE)
      PAR2.chrom.bound<-min(cny.res$start[cny.res$chrom%in%c("26")],na.rm=TRUE)
    }else if(sexes%in%c("female")|cohort%in%c("BRCA")){
      PAR1.chrom.bound<-2781479
      PAR2.chrom.bound<-155701383
    }
    
    segcompile.par1<-segcompile[segcompile$END<=PAR1.chrom.bound&
                                  segcompile$CONTIG%in%c("chrX"),]
    segcompile.par2<-segcompile[segcompile$START>=PAR2.chrom.bound&
                                  segcompile$CONTIG%in%c("chrX"),]
    
    norm.factor<-unique((
      segcompile$normalized_coverage[
        !segcompile$CONTIG%in%c("chrX")]*segcompile$phased_AF[
          !segcompile$CONTIG%in%c("chrX")])/segcompile$A[
            !segcompile$CONTIG%in%c("chrX")])
    norm.factor<-norm.factor[!is.na(norm.factor)&!duplicated(norm.factor)]
    
    segcompile.par1$A_corr<-unlist((
      segcompile.par1$normalized_coverage*segcompile.par1$phased_AF)/norm.factor[1]*(
      0.5*tmp.ploid+(1/tmp.pur)-1)-(1/tmp.pur)+1)
    segcompile.par1$B_corr<-unlist((
      segcompile.par1$normalized_coverage*(
        1-segcompile.par1$phased_AF))/norm.factor[1]*(
      0.5*tmp.ploid+(1/tmp.pur)-1)-(1/tmp.pur)+1)
    
    segcompile.par2$A_corr<-unlist((
      segcompile.par2$normalized_coverage*segcompile.par2$phased_AF)/norm.factor[1]*(
        0.5*tmp.ploid+(1/tmp.pur)-1)-(1/tmp.pur)+1)
    segcompile.par2$B_corr<-unlist((
      segcompile.par2$normalized_coverage*(1-segcompile.par2$phased_AF))/norm.factor[1]*(
        0.5*tmp.ploid+(1/tmp.pur)-1)-(1/tmp.pur)+1)
    
    par1.tmp<-data.table(chr_arm="PAR1",haplotype=c("A","B"),
                         sample_id=gsub("_AD_corrected_read_counts\\.txt","",
                                        readcov.dir.male[i]),
                         haplotype_mean=c(median(segcompile.par1$A_corr,na.rm=TRUE),
                         median(segcompile.par1$B_corr,na.rm=TRUE)))
    par2.tmp<-data.table(chr_arm="PAR2",haplotype=c("A","B"),
                         sample_id=gsub("_AD_corrected_read_counts\\.txt","",
                                        readcov.dir.male[i]),
                         haplotype_mean=c(median(segcompile.par2$A_corr,na.rm=TRUE),
                                          median(segcompile.par2$B_corr,na.rm=TRUE)))
    
    hap.mean.tmp<-rbind(par1.tmp,par2.tmp)
    hap.mean.dt<-rbind(hap.mean.dt,hap.mean.tmp)
  }
}

dir.create(paste0("X_chrom_deseq/",cohort.list))
write.table(hap.mean.dt,paste0(
                          "X_chrom_deseq/",
                          cohort.list,"/median_PAR_by_sample.txt"),
            sep='\t',quote=F,row.names=F)
