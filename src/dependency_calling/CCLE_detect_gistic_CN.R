library(data.table)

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

cutoff.table<-fread("CCLE_dat/X_phased/CN_cutoff_table_by_sample.txt")

cohort.list<-c("ACC","BLCA","LGG","BRCA","CESC","CHOL","CRC","ESCA","GBM",
               "HNSC","KICH","KIRC","KIRP","LIHC","LUAD","LUSC","DLBC","MESO",
               "OV","PAAD","PCPG","SARC","SKCM","PRAD","TGCT",
               "STAD","THYM","THCA","UCS","UCEC","UVM")
overlap.outs<-data.table()

fc.cut<-0

for(chrt in cohort.list){
  print(chrt)
  if(file.exists(paste0("TCGA_phase/",chrt,
                        "/gistic/gistic_outs/Xa/review/",
                        chrt,".broad.ta_05.td_1.brlen_0.5.conf_75.amp_genes.conf_75.txt"))){
    amp.genes<-fread(paste0("TCGA_phase/",chrt,
                            "/gistic/gistic_outs/Xa/review/",
                            chrt,".broad.ta_05.td_1.brlen_0.5.conf_75.amp_genes.conf_75.txt"))
    
    colnames(amp.genes)<-unlist(amp.genes[1,])
    
    cgc.amped<-unlist(amp.genes[4,grep("X",colnames(amp.genes)),with=FALSE])
    
    if(length(cgc.amped)>0){
      tmp.amp.dt<-data.table(cohort=chrt,chr="X",start=as.numeric(gsub(
        "chrX:|-[0-9]+","",cgc.amped)),end=as.numeric(gsub(
          "^.*-","",cgc.amped)),
                             group="gistic amplified Xa",
                             change=1)
    }else{
      tmp.amp.dt<-data.table()
    }
  }else{
    tmp.amp.dt<-data.table()
  }
  
  if(file.exists(paste0("TCGA_phase/",chrt,
                        "/gistic/gistic_outs/Xa/review/",
                        chrt,".broad.ta_05.td_1.brlen_0.5.conf_75.del_genes.conf_75.txt"))){  
    del.genes<-fread(paste0("TCGA_phase/",chrt,
                            "/gistic/gistic_outs/Xa/review/",
                            chrt,".broad.ta_05.td_1.brlen_0.5.conf_75.del_genes.conf_75.txt"))
    
    colnames(del.genes)<-unlist(del.genes[1,])
    
    cgc.del<-unlist(del.genes[4,grep("X",colnames(del.genes)),with=FALSE])
    
    if(length(cgc.del)>0){
      tmp.del.dt<-data.table(cohort=chrt,chr="X",start=as.numeric(gsub(
        "chrX:|-[0-9]+","",cgc.del)),end=as.numeric(gsub(
          "^.*-","",cgc.del)),
        group="gistic deleted Xa",
        change=-1)
    }else{
      tmp.del.dt<-data.table()
    }
  }else{
    tmp.del.dt<-data.table()
  }
  
  if(file.exists(paste0("TCGA_phase/",chrt,
                        "/gistic/gistic_outs/Xi/review/",
                        chrt,".broad.ta_05.td_1.brlen_0.5.conf_75.amp_genes.conf_75.txt"))){
    amp.genesi<-fread(paste0("TCGA_phase/",chrt,
                             "/gistic/gistic_outs/Xi/review/",
                             chrt,".broad.ta_05.td_1.brlen_0.5.conf_75.amp_genes.conf_75.txt"))
    
    colnames(amp.genesi)<-unlist(amp.genesi[1,])
    
    cgc.ampedi<-unlist(amp.genesi[4,grep("X",colnames(amp.genesi)),with=FALSE])
    
    if(length(cgc.ampedi)>0){
      tmp.amp.dti<-data.table(cohort=chrt,chr="X",start=as.numeric(gsub(
        "chrX:|-[0-9]+","",cgc.ampedi)),end=as.numeric(gsub(
          "^.*-","",cgc.ampedi)),
        group="gistic amplified Xi",
        change=1)
    }else{
      tmp.amp.dti<-data.table()
    }
  }else{
    tmp.amp.dti<-data.table()
  }
  
  if(file.exists(paste0("TCGA_phase/",chrt,
                        "/gistic/gistic_outs/Xi/review/",
                        chrt,".broad.ta_05.td_1.brlen_0.5.conf_75.del_genes.conf_75.txt"))){  
    deli.genes<-fread(paste0("TCGA_phase/",chrt,
                             "/gistic/gistic_outs/Xi/review/",
                             chrt,".broad.ta_05.td_1.brlen_0.5.conf_75.del_genes.conf_75.txt"))
    
    colnames(deli.genes)<-unlist(deli.genes[1,])
    
    cgc.deli<-unlist(deli.genes[4,grep("X",colnames(deli.genes)),with=FALSE])
    
    if(length(cgc.deli)>0){
      tmp.del.dti<-data.table(cohort=chrt,chr="X",start=as.numeric(gsub(
        "chrX:|-[0-9]+","",cgc.deli)),end=as.numeric(gsub(
          "^.*-","",cgc.deli)),
        group="gistic deleted Xi",
        change=-1)
    }else{
      tmp.del.dti<-data.table()
    }
  }else{
    tmp.del.dti<-data.table()
  }
  
  overlap.outs<-rbind(overlap.outs,tmp.amp.dt,tmp.del.dt,
                      tmp.amp.dti,tmp.del.dti)
}

cn.all.fem<-fread(cmd=paste0("grep X /czlab/mleventh/CCLE_phase/AS_CN_analyze/review/recover/all_allele_frac.txt"))
colnames(cn.all.fem)<-colnames(fread(paste0("/czlab/mleventh/CCLE_phase/AS_CN_analyze/review/recover/all_allele_frac.txt"),nrows = 0))

cn.all.male<-fread(cmd=paste0("grep Xa /czlab/mleventh/CCLE_phase/AS_CN_analyze/review/recover/all_male_allele_frac.txt"))
colnames(cn.all.male)<-colnames(fread(paste0("/czlab/mleventh/CCLE_phase/AS_CN_analyze/review/recover/all_male_allele_frac.txt"),nrows = 0))

cutoff.table$cohort<-cutoff.table$oncotree_code
cutoff.table$cohort[cutoff.table$oncotree_code%in%c("GB")]<-"GBM"
cutoff.table$cohort[cutoff.table$oncotree_code%in%c("GNOS")]<-"LGG"
cutoff.table$cohort[cutoff.table$oncotree_code%in%c("COAD","READ")]<-"CRC"
cutoff.table$cohort[cutoff.table$oncotree_code%in%c("HCC")]<-"LIHC"
cutoff.table$cohort[cutoff.table$oncotree_code%in%c("THAP","THFO")]<-"THCA"
cutoff.table$cohort[cutoff.table$oncotree_code%in%c("OS","DDCHS","FIBS","ERMS","ARMS","LMS")]<-"SARC"
cutoff.table$cohort[cutoff.table$oncotree_code%in%c("HCC")]<-"LIHC"
cutoff.table$cohort[cutoff.table$oncotree_code%in%c("HGSOC")]<-"OV"
cutoff.table$cohort[cutoff.table$oncotree_code%in%c("CCRCC")]<-"KIRC"
cutoff.table$cohort[cutoff.table$oncotree_code%in%c("IHCH")]<-"CHOL"
cutoff.table$cohort[cutoff.table$oncotree_code%in%c("BRCA","IDC","BRCANOS","ILC")]<-"BRCA"
cutoff.table$cohort[cutoff.table$oncotree_code%in%c("MEL")]<-"SKCM"

cutoff.table.tcga<-cutoff.table[cutoff.table$cohort%in%overlap.outs$cohort,]
gistic.cutoff<-overlap.outs[overlap.outs$cohort%in%cutoff.table.tcga$cohort,]

gistic.cutoff$chr<-gsub("gistic amplified |gistic deleted ","",gistic.cutoff$group)

unique.cells<-unique(c(cn.all.male$sample_id[
  cn.all.male$sample_id%in%cutoff.table.tcga$sample_id],
  cn.all.fem$sample_id[
    cn.all.fem$sample_id%in%cutoff.table.tcga$sample_id]))

stat.cells<-data.table()
for(cell in unique.cells){
  cut.sample<-cutoff.table.tcga[cutoff.table.tcga$sample_id%in%c(cell)]
  gistic.res<-gistic.cutoff[gistic.cutoff$cohort%in%c(cut.sample$cohort)]
  
  stat.tmp<-data.table(sample_id=cell,chr=gistic.res$chr,
                       start=gistic.res$start,end=gistic.res$end,
                       cohort=cut.sample$cohort,xa_gain=FALSE,xa_loss=FALSE,
                       xi_gain=FALSE,xi_loss=FALSE,CN=NA)
  
  if(cell%in%cn.all.male$sample_id){
    tmp.dt<-cn.all.male[cn.all.male$sample_id%in%c(cell),]
  }else if(cell%in%cn.all.fem$sample_id){
    tmp.dt<-cn.all.fem[cn.all.fem$sample_id%in%c(cell),]
  }
  
  for(i in 1:nrow(gistic.res)){
    gistic.tmp<-gistic.res[i,]
    
    overlap.dat<-determine_anchor_overlap(gistic.tmp,tmp.dt)
    
    cn.out<-median(tmp.dt$CN[unique(overlap.dat$rep2_idx)],na.rm=TRUE)
    stat.tmp$CN[i]<-cn.out
    
    if(grepl("amp",gistic.tmp$group)){
      stat.tmp[i,paste0(gsub("gistic amplified ","",tolower(gistic.tmp$group)),
                        "_gain")]<-round(cn.out)>round(cut.sample$gain.thresh)
    }else if(grepl("del",gistic.tmp$group)){
      stat.tmp[i,paste0(gsub("gistic deleted ","",tolower(gistic.tmp$group)),
                        "_loss")]<-round(cn.out)<round(cut.sample$loss.thresh.auto)
    }
  }
  
  stat.cells<-rbind(stat.cells,stat.tmp,fill=TRUE)
}

write.table(stat.cells,"CCLE_phase/AS_CN_analyze/CCLE_TCGA_gistic_changes.txt",
            sep='\t',quote=F,row.names=F)

