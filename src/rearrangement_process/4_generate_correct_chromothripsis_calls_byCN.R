library(data.table)

cohort.list<-c("ACC",
               "BLCA","LGG","BRCA","CESC","CHOL","CRC","ESCA","GBM",
               "HNSC","KICH","KIRC","KIRP","LIHC","LUAD","LUSC","DLBC","MESO",
               "OV","PAAD","PCPG","SARC","SKCM","PRAD",
               "STAD","TGCT","THYM","THCA","UCS","UCEC","UVM")

complex.dt<-data.table()
for(cohort in cohort.list){
  tmpfile<-fread(paste0("X_chrom_deseq",
                        "complex_event_count_review_withmet_strict_",
                        cohort,"_subclonal.txt"))
  
  
  complex.dt<-rbind(complex.dt,tmpfile)
}

write.table(complex.dt,"X_chrom_deseq/complex_event_count_review_withmet_strict_subclonal.txt",
            sep='\t',quote=F,row.names=F)