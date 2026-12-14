library(ggplot2)
library(data.table)
library(glue)
library(stringr)

## test if a certain percentage of conditions are true, default to 99%
## condition: logical condition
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
#else if(ov.pur.ploid$abs2_ploidy_WGS[
#   ov.pur.ploid$tumor_submitter_id%in%c(samp)
# ]>=3&(any(tmpdat$active_x%in%c("A")&tmpdat$A_corr<1.5,na.rm=TRUE)|
#    any(tmpdat$active_x%in%c("B")&tmpdat$B_corr<1.5,na.rm=TRUE))){
#   assignment.tmp<-data.table(sample=samp,cohort=cohort,
#                              group="Relative segmental Xa loss",
#                              ploidy=ov.pur.ploid$abs2_ploidy_WGS[
#                                ov.pur.ploid$tumor_submitter_id%in%c(samp)
#                              ])
#   assignment.table<-rbind(assignment.table,assignment.tmp)
# }else if(ov.pur.ploid$abs2_ploidy_WGS[
#   ov.pur.ploid$tumor_submitter_id%in%c(samp)
# ]>=3&(any(tmpdat$inactive_x%in%c("A")&tmpdat$A_corr<1.5,na.rm=TRUE))|
#       (any(tmpdat$inactive_x%in%c("B")&tmpdat$B_corr<1.5,na.rm=TRUE))){
#   assignment.tmp<-data.table(sample=samp,cohort=cohort,
#                              group="Relative segmental Xi loss",
#                              ploidy=ov.pur.ploid$abs2_ploidy_WGS[
#                                ov.pur.ploid$tumor_submitter_id%in%c(samp)
#                              ])
#   assignment.table<-rbind(assignment.table,assignment.tmp)
#}

hypergeom_test<-function(x,m,n,k){
  # x: number of successes
  # m: number of successes in population
  # n: size of population
  # k: number of draws
  return(1-phyper(x-1,m,n-m,k))
}

assignment.table<-data.table()
chr.arms<-fread("/czdata/References/GRCh38/ChrArms.txt")

p.bound<-chr.arms$right[chr.arms$label%in%c("chrXp")]

armlen.p<-chr.arms$right[chr.arms$label%in%c("chrXp")]
armlen.q<-chr.arms$right[chr.arms$label%in%c("chrXq")]-chr.arms$left[chr.arms$label%in%c("chrXq")]


# cohort.list<-c("OV_inocras","BRCA","GBM","UVM","LGG",
#                "KICH","KIRC","KIRP","ESCA","UCS","CESC",
#                "THCA","TGCT","PAAD","MESO","CHOL","THYM",
#                "ACC","DLBC","PCPG")

cohort.list<-c("ACC","BLCA","LGG","BRCA","CESC","CHOL","CRC","ESCA","GBM",
               "HNSC","KICH","KIRC","KIRP","LIHC","LUAD","LUSC","DLBC","MESO",
               "OV","PAAD","PCPG","SARC","SKCM",
               "PRAD",
               "STAD","TGCT","THYM","THCA","UCS","UCEC","UVM")
for(cohort in cohort.list){
  print(cohort)
  
  # xi.01.brca<-fread(glue(
  #   "/czlab/mleventh/TCGA_phase/{cohort}/CN_summary_dat/Xi_{cohort}_del_samples.txt"))
  # xi.12.brca<-fread(glue(
  #   "/czlab/mleventh/TCGA_phase/{cohort}/CN_summary_dat/{cohort}_one_two_samples.txt"))
  # xi.11.brca<-fread(glue(
  #   "/czlab/mleventh/TCGA_phase/{cohort}/CN_summary_dat/flat_{cohort}_samples.txt"))
  # xi.22.brca<-fread(glue(
  #   "/czlab/mleventh/TCGA_phase/{cohort}/CN_summary_dat/{cohort}_two_two_samples.txt"))
  # xi.02.brca<-fread(glue(
  #   "/czlab/mleventh/TCGA_phase/{cohort}/CN_summary_dat/{cohort}_zero_two_samples.txt"))
  # xi.13.brca<-fread(glue(
  #   "/czlab/mleventh/TCGA_phase/{cohort}/CN_summary_dat/{cohort}_one_three_samples.txt"))
  # 
  # flat.sample<-rbind(xi.01.brca,xi.12.brca,xi.11.brca,xi.22.brca,
  #                    xi.02.brca)
  
  if(!cohort%in%c("OV_inocras")){
    individ<-fread(paste0("TCGA_terra_metadata/",cohort,"_participant.tsv"))
  }else{
    individ<-data.table(gender="",submitter_id="")
  }
  
  if(!file.exists(glue(
    "/czlab/mleventh/TCGA_phase/{cohort}/AS_CN_analyze/review/recover/CN_annotated_segfiles.txt"))){
    next
  }
  segdat<-fread(glue(
    "/czlab/mleventh/TCGA_phase/{cohort}/AS_CN_analyze/review/recover/CN_annotated_segfiles.txt"))
  
  segdat$Chromosome<-gsub("chr","",segdat$Chromosome)
  total<-length(unique(segdat$sample_id))
  
  if(cohort%in%c("OV_inocras","UCEC","UCS","CESC","OV")){
    seg.assign<-fread(glue(
      "/czlab/mleventh/TCGA_phase/{cohort}/RNA_correct_phase/review/recover/CN_Xi_Xa_annotated_segments.txt"))
  }else{
    # seg.assign<-fread(glue(
    #   "/czlab/mleventh/TCGA_phase/{cohort}/RNA_correct_phase/CN_Xi_Xa_annotated_segments_male.txt"))
    if(file.exists(glue(
      "/czlab/mleventh/TCGA_phase/{cohort}/RNA_correct_phase/review/recover/CN_Xi_Xa_annotated_segments_withmale_phase.txt"))){
      
      
      seg.assign<-fread(glue(
        "/czlab/mleventh/TCGA_phase/{cohort}/RNA_correct_phase/review/recover/CN_Xi_Xa_annotated_segments_withmale_phase.txt"))
    }else{
      next
    }
    ## remove PARs for male samples
    seg.assign<-seg.assign[!(gsub("-[A-Z0-9]+$","",seg.assign$sample_id)%in%individ$submitter_id[
      individ$gender%in%c("male")]&(seg.assign$Start<2781479|
                                      seg.assign$End>155701383)
    )]
  }
  seg.assign$Chromosome<-gsub("chr","",seg.assign$Chromosome)
  ov.pur.ploid<-fread(glue(
    "/czdata/mleventh/TCGA_terra_metadata/abs_review/{cohort}_review.tsv"))
  
  if(c("abs2_manual_review_ploidy")%in%colnames(ov.pur.ploid)){
    ov.pur.ploid$abs2_ploidy_WGS<-as.numeric(ov.pur.ploid$abs2_manual_review_ploidy)
    ov.pur.ploid$abs2_purity_WGS<-as.numeric(ov.pur.ploid$abs2_manual_review_purity)
  }
  
  ov.pur.ploid<-ov.pur.ploid[!duplicated(ov.pur.ploid$tumor_submitter_id)]
  
  if(file.exists(paste0("/czlab/mleventh/TCGA_phase/",cohort,
                        "/AS_CN_analyze/review/recover/median_CN_by_sample_chr_armfemale.txt"))){
    female.arm<-fread(paste0("/czlab/mleventh/TCGA_phase/",cohort,
                             "/AS_CN_analyze/review/recover/median_CN_by_sample_chr_armfemale.txt"))
  }else{
    female.arm<-data.table()
  }
  
  if(file.exists(paste0("/czlab/mleventh/TCGA_phase/",cohort,
                        "/AS_CN_analyze/review/recover/median_CN_by_sample_chr_armmale.txt"))){
    male.arm<-fread(paste0("/czlab/mleventh/TCGA_phase/",cohort,
                           "/AS_CN_analyze/review/recover/median_CN_by_sample_chr_armmale.txt"))
  }else{
    male.arm<-data.table()
  }
  
  arm.dist<-rbind(male.arm,female.arm)
  
  ### start with non-WGD for now
  # arm.dist.auto<-arm.dist[arm.dist$sample_id%in%ov.pur.ploid$tumor_submitter_id[
  #   ov.pur.ploid$abs2_ploidy_WGS<3]&!grepl("X|PAR",arm.dist$chr_arm),]
  arm.dist.auto<-arm.dist[!grepl("X|PAR|13p|14p|15p|21p|22p",
                                 arm.dist$chr_arm),]
  
  for(samp in unique(segdat$sample_id)){
    if(samp%in%seg.assign$sample_id){
      print(samp)
      
      assignment.tmp<-data.table(sample=samp,cohort=cohort,
                                 `Loss of Xa`=0,
                                 `Gain of Xa`=0,
                                 `Loss of Xi`=0,
                                 `Gain of Xi`=0,
                                 `Arm-level Xi gain`=0,
                                 `Arm-level Xi loss`=0,
                                 `Arm-level Xa gain`=0,
                                 `Arm-level Xa loss`=0,
                                 `Segmental Xa gain`=0,
                                `Segmental Xa loss`=0,
                                 `Segmental Xi gain`=0,
                                 `Segmental Xi loss`=0,
                                 `Homozygous deletion`=0,
                                 `Homozygous gain`=0,
                                 ploidy=ov.pur.ploid$abs2_ploidy_WGS[
                                   ov.pur.ploid$tumor_submitter_id%in%c(samp)
                                 ],
                                purity=ov.pur.ploid$abs2_purity_WGS[
                                  ov.pur.ploid$tumor_submitter_id%in%c(samp)
                                ])
      
      tmpdat<-seg.assign[seg.assign$sample_id%in%c(samp)&
                           seg.assign$Chromosome%in%c("X")&
                           (!is.na(seg.assign$A_corr)|
                              !is.na(seg.assign$B_corr)),]
      
      tmp.ploid<-ov.pur.ploid$abs2_ploidy_WGS[
        ov.pur.ploid$tumor_submitter_id%in%c(samp)]
      
      arm.dist.sample<-arm.dist.auto[arm.dist.auto$sample_id%in%c(samp),]
      
      tmp.ploid<-median(arm.dist.sample$haplotype_mean,na.rm=TRUE)
      
      stdev<-stats::mad(arm.dist.sample$haplotype_mean,na.rm=TRUE)
      
      if(all(is.na(tmpdat$B_corr))){
        tmpdat$B_corr<-round(tmp.ploid)
      }
      
      tmpdat$A_corr<-round(tmpdat$A_corr)
      tmpdat$B_corr<-round(tmpdat$B_corr)
      
      ploidy.floor<-round(tmp.ploid-stdev)
      ploidy.ceil<-round(tmp.ploid+stdev)
      
      if((all(tmpdat$inactive_x%in%c("A"))&perc.true(tmpdat$A_corr<ploidy.floor#&
                                                     #round(tmpdat$A_corr)==0
                                                     ))|
         (all(tmpdat$inactive_x%in%c("B"))&perc.true(tmpdat$B_corr<ploidy.floor#&
                                                     #round(tmpdat$B_corr)==0
                                                     ))){
        assignment.tmp$`Loss of Xi`<-1
      }
      
      if((all(tmpdat$active_x%in%c("A"))&perc.true(tmpdat$A_corr<ploidy.floor#&
                                                   #round(tmpdat$A_corr)==0
                                                   ))|
         (all(tmpdat$active_x%in%c("B"))&perc.true(tmpdat$B_corr<ploidy.floor#&
                                                   #round(tmpdat$B_corr)==0)
          ))){
        assignment.tmp$`Loss of Xa`<-1
      }
      
      if((all(tmpdat$inactive_x%in%c("A"))&perc.true(tmpdat$A_corr>ploidy.ceil))|
         (all(tmpdat$inactive_x%in%c("B"))&perc.true(tmpdat$B_corr>ploidy.ceil))){
        assignment.tmp$`Gain of Xi`<-1
      }
      
      if((all(tmpdat$active_x%in%c("A"))&perc.true(tmpdat$A_corr>ploidy.ceil))|
         (all(tmpdat$active_x%in%c("B"))&perc.true(tmpdat$B_corr>ploidy.ceil))){
        assignment.tmp$`Gain of Xa`<-1
      }
      
      if((all(tmpdat$active_x%in%c("A"))&perc.true(tmpdat$A_corr[tmpdat$Start<=p.bound]>ploidy.ceil))|
         (all(tmpdat$active_x%in%c("B"))&perc.true(tmpdat$B_corr[
           tmpdat$Start<=p.bound]>ploidy.ceil))|
         (all(tmpdat$active_x%in%c("A"))&perc.true(tmpdat$A_corr[tmpdat$End>p.bound]>ploidy.ceil))|
         (all(tmpdat$active_x%in%c("B"))&perc.true(tmpdat$B_corr[
           tmpdat$End>p.bound]>ploidy.ceil))){
        assignment.tmp$`Arm-level Xa gain`<-1
      }
      
      if((all(tmpdat$inactive_x%in%c("A"))&perc.true(tmpdat$A_corr[tmpdat$Start<=p.bound]>ploidy.ceil))|
         (all(tmpdat$inactive_x%in%c("B"))&perc.true(tmpdat$B_corr[
           tmpdat$Start<=p.bound]>ploidy.ceil))|
         (all(tmpdat$inactive_x%in%c("A"))&perc.true(tmpdat$A_corr[tmpdat$End>p.bound]>ploidy.ceil))|
         (all(tmpdat$inactive_x%in%c("B"))&perc.true(tmpdat$B_corr[
           tmpdat$End>p.bound]>ploidy.ceil))){
        assignment.tmp$`Arm-level Xi gain`<-1
      }
      
      if((all(tmpdat$active_x%in%c("A"))&perc.true(tmpdat$A_corr[tmpdat$Start<=p.bound]<ploidy.floor#&
                                                   #round(tmpdat$A_corr[tmpdat$Start<=p.bound])==0
                                                   ))|
         (all(tmpdat$active_x%in%c("B"))&perc.true(tmpdat$B_corr[tmpdat$Start<=p.bound]<ploidy.floor#&
                                                   #round(tmpdat$B_corr[tmpdat$Start<=p.bound])==0
                                                   ))|
         (all(tmpdat$active_x%in%c("A"))&perc.true(tmpdat$A_corr[tmpdat$End>p.bound]<ploidy.floor#&
                                                   #round(tmpdat$A_corr[tmpdat$End>p.bound])==0
                                                   ))|
         (all(tmpdat$active_x%in%c("B"))&perc.true(tmpdat$B_corr[tmpdat$End>p.bound]<ploidy.floor#&
                                                   #round(tmpdat$B_corr[tmpdat$End>p.bound])==0
                                                   ))){
        assignment.tmp$`Arm-level Xa loss`<-1
      }
      
      if((all(tmpdat$inactive_x%in%c("A"))&perc.true(tmpdat$A_corr[tmpdat$Start<=p.bound]<ploidy.floor#&
                                                     #round(tmpdat$A_corr[tmpdat$Start<=p.bound])==0
                                                     ))|
         (all(tmpdat$inactive_x%in%c("B"))&perc.true(tmpdat$B_corr[tmpdat$Start<=p.bound]<ploidy.floor#&
                                                     #round(tmpdat$B_corr[tmpdat$Start<=p.bound])==0
                                                     ))|
         (all(tmpdat$inactive_x%in%c("A"))&perc.true(tmpdat$A_corr[tmpdat$End>p.bound]<ploidy.floor#&
                                                     #round(tmpdat$A_corr[tmpdat$End>p.bound])==0
                                                     ))|
         (all(tmpdat$inactive_x%in%c("B"))&perc.true(tmpdat$B_corr[tmpdat$End>p.bound]<ploidy.floor#&
                                                     #round(tmpdat$B_corr[tmpdat$End>p.bound])==0
                                                     ))){
        assignment.tmp$`Arm-level Xi loss`<-1
      }
      
      if((any(tmpdat$A_corr[tmpdat$active_x%in%c("A")]<ploidy.floor|
              tmpdat$A_corr[tmpdat$active_x%in%c("A")]==0,na.rm=TRUE))|
         (any(tmpdat$B_corr[tmpdat$active_x%in%c("B")]<ploidy.floor|
              tmpdat$B_corr[tmpdat$active_x%in%c("B")]==0,na.rm=TRUE))){
        assignment.tmp$`Segmental Xa loss`<-1
      }
      
      if((any(tmpdat$A_corr[tmpdat$inactive_x%in%c("A")]<ploidy.floor|
              round(tmpdat$A_corr[tmpdat$inactive_x%in%c("A")])==0,na.rm=TRUE))|
         (any(tmpdat$B_corr[tmpdat$inactive_x%in%c("B")]<ploidy.floor|
              round(tmpdat$B_corr[tmpdat$inactive_x%in%c("B")])==0,na.rm=TRUE))){
        assignment.tmp$`Segmental Xi loss`<-1
      }
      
      if((any(tmpdat$A_corr[tmpdat$active_x%in%c("A")]>ploidy.ceil,na.rm=TRUE))|
         (any(tmpdat$B_corr[tmpdat$active_x%in%c("B")]>ploidy.ceil,na.rm=TRUE))){
        assignment.tmp$`Segmental Xa gain`<-1
      }
      
      if((any(tmpdat$A_corr[tmpdat$inactive_x%in%c("A")]>ploidy.ceil,na.rm=TRUE))|
         (any(tmpdat$B_corr[tmpdat$inactive_x%in%c("B")]>ploidy.ceil,na.rm=TRUE))){
        assignment.tmp$`Segmental Xi gain`<-1
      }
      
      if(nrow(tmpdat[(tmpdat$A_corr<ploidy.floor&
                       round(tmpdat$A_corr)==0)&(tmpdat$B_corr<ploidy.floor&
                                                 round(tmpdat$B_corr)==0)&
                      tmpdat$length>1e6&
                      round(tmpdat$A_corr)==round(tmpdat$B_corr),])>0){
        assignment.tmp$`Homozygous deletion`<-1
      }
      
      if(nrow(tmpdat[tmpdat$A_corr>ploidy.ceil&tmpdat$B_corr>ploidy.ceil&
                     tmpdat$length>1e6&
                     round(tmpdat$A_corr)==round(tmpdat$B_corr),])>0){
        assignment.tmp$`Homozygous gain`<-1
      }
    assignment.table<-rbind(assignment.table,assignment.tmp)
    }
  }
}

write.table(assignment.table,
            "/czlab/mleventh/TCGA_phase/X_chrom_deseq/recover/X_count_table_all_cohort_matrix_OV_review_purity_mets_anno.txt",
            sep='\t',quote=F,row.names=F)

assignment.table<-fread("/czlab/mleventh/TCGA_phase/X_chrom_deseq/recover/X_count_table_all_cohort_matrix_OV_review_purity_mets_anno.txt")

crc.gain.part<-participant.tables[participant.tables$submitter_id%in%
                                    gsub("-[0-9A-Z]+$","",
                                         assignment.table$sample[assignment.table$cohort%in%c("CRC")&
                                                              (assignment.table$`Gain of Xa`==1|
                                                                assignment.table$`Arm-level Xa gain`==1)])]
crc.gain.part$group<-"Xa gain"
crc.part<-participant.tables[participant.tables$submitter_id%in%
                                    gsub("-[0-9A-Z]+$","",
                                  assignment.table$sample[assignment.table$cohort%in%c("CRC")&
                                                            assignment.table$`Gain of Xa`==0&
                                                            assignment.table$`Arm-level Xa gain`==0])]
crc.part$group<-"No Xa gain"

crc.age.test<-rbind(crc.gain.part,crc.part)

tcga.clin<-fread("RNAseq_ref/clinical_pancan.txt")

crc.age.clin<-merge(crc.age.test,tcga.clin,by.x=c("submitter_id"),
                    by.y=c("bcr_patient_barcode"))
ggplot(crc.age.test,aes(x=group,y=age_at_diagnosis/365))+geom_boxplot()+facet_wrap(~project_id)

crc.early.onset<-crc.age.test[(crc.age.test$age_at_diagnosis/365)<50]
early.onset.gain<-crc.early.onset[crc.early.onset$submitter_id%in%
                                    gsub("-[0-9A-Z]+$","",
                                         assignment.table$sample[assignment.table$cohort%in%c("CRC")&
                                              (assignment.table$`Gain of Xa`==1|
                                             assignment.table$`Arm-level Xa gain`==1)])]
crc.parts<-participant.tables[participant.tables$submitter_id%in%
                                gsub("-[0-9A-Z]+$","",
                                     assignment.table$sample[assignment.table$cohort%in%c("CRC")])]
hyper.p<-1-phyper(nrow(early.onset.gain)-1,nrow(crc.gain.part),nrow(crc.age.test),nrow(crc.early.onset))

## test if enriched for distant met
crc.age.clin$distant_metastasis<-0
crc.age.clin$distant_metastasis[grepl("Metastatic",
                                     crc.age.clin$new_tumor_event_type)]<-1

met.xa<-nrow(crc.age.clin[crc.age.clin$group%in%c("Xa gain")&
                            crc.age.clin$distant_metastasis==1])
met.all<-nrow(crc.age.clin[crc.age.clin$distant_metastasis==1])

x.gain.all<-nrow(crc.age.clin[crc.age.clin$group%in%c("Xa gain")])
allsamp<-nrow(crc.age.clin)

hyper.p<-hypergeom_test(met.xa,met.all,allsamp,x.gain.all)
# gained.xa<-assignment.table[assignment.table$cohort%in%c("CRC")&
#                               assignment.table$ploidy<=2.5&
#                               assignment.table$`Gain of Xa`>=1]
# 
# assignment.nonmat<-fread("/czlab/mleventh/TCGA_phase/X_chrom_deseq/X_count_table_all_cohort_reploid_with_male_nonwgd_stdev.txt")
# assignment.nonmat<-assignment.nonmat[!duplicated(assignment.nonmat),]
# assignment.nonmat.crc.gain<-assignment.nonmat[assignment.nonmat$cohort%in%c("CRC")&
#                                                 grepl("Gain of Xa",
#                                                      assignment.nonmat$group),]
# assignment.nonmat.crc.gain[!assignment.nonmat.crc.gain$sample%in%
#                              gained.xa$sample]
# 
# assignment.table[assignment.table$sample%in%assignment.nonmat.crc.gain$sample[
#   !assignment.nonmat.crc.gain$sample%in%gained.xa$sample]]
## upset plot
participants<-dir("TCGA_terra_metadata/",pattern="participant.tsv")
participant.tables<-data.table()

for(i in 1:length(participants)){
  tmp.part<-fread(paste0("TCGA_terra_metadata/",participants[i]))
  participant.tables<-rbind(tmp.part,participant.tables,
                            fill=TRUE)
}

male.mat<-assignment.table[gsub("-[0-9A-Z]+$",
                                "",assignment.table$sample)%in%
                             participant.tables$submitter_id[
                               participant.tables$gender%in%c("male")],]

groups<-colnames(assignment.table)[!grepl("sample|cohort|Xi|ploidy|Homo",
                                          colnames(assignment.table))]
male.mat$`Segmental Xa gain`[male.mat$`Gain of Xa`==1|
                               male.mat$`Arm-level Xa gain`==1]<-0
male.mat$`Arm-level Xa gain`[male.mat$`Gain of Xa`==1]<-0
male.mat$`Segmental Xa loss`[male.mat$`Loss of Xa`==1|
                               male.mat$`Arm-level Xa loss`==1]<-0
male.mat$`Arm-level Xa loss`[male.mat$`Loss of Xa`==1]<-0

c25 <- c(
  "dodgerblue2", "#E31A1C", # red
  "green4",
  "#6A3D9A", # purple
  "#FF7F00", # orange
  "deeppink1", "gold1",
  "skyblue2", "#FB9A99", # lt pink
  "palegreen2",
  "#CAB2D6", # lt purple
  "#FDBF6F", # lt orange
  "gray70", "khaki2",
  "maroon", "orchid1", "black", "blue1", "steelblue4",
  "darkturquoise", "green1", "yellow4", "yellow3",
  "darkorange4", "brown","#1F77B4", "#9edae5","#8c564b","#17becf",
  "#f7b6d2","#ff7f0e","#9467bd","#e377c2","#7f7f7f","#bcbd22"
)

tcga.colors<-fread("/czdata/mleventh/ref/TCGA_hex.tsv")

col.list<-c()
for(i in 1:length(unique(male.mat$cohort))){
  col.list<-c(col.list,paste0(unique(male.mat$cohort)[i],"=",tcga.colors$`Hex Colors`[
    tcga.colors$`Study Abbreviation`%in%c(unique(male.mat$cohort)[i])
  ]))
}

ComplexUpset::upset(
  male.mat,
  groups,
  max_size=1000,
  base_annotations=list(
    'Intersection size'=intersection_size(
      counts=FALSE,
      mapping=aes(fill=cohort))+
        scale_fill_manual(values=c("ACC"="#C1A72F",
                                    "BLCA"="#FAD2D9","LGG"="#D49DC7",
                                    "BRCA"="#ED2891","CHOL"="#104A7F",
                                   "CRC"="#9EDDF9",
                                    "ESCA"="#007EB5","GBM"="#B2509E",
                                   "HNSC"="#97D1A9",
                                    "KICH"=c25[9],
                                    "KIRC"=c25[10],"KIRP"=c25[11],"LIHC"=c25[12],
                                    "LUAD"=c25[13],"LUSC"=c25[14],
                                    "DLBC"=c25[15],"MESO"=c25[16],"PAAD"=c25[17],
                                    "PCPG"=c25[18],"SARC"=c25[19],
                                    "SKCM"=c25[20],"PRAD"=c25[21],"STAD"=c25[22],
                                    "TGCT"=c25[23],"THYM"=c25[24],
                                    "THCA"=c25[25],"UVM"=c25[26])
    )+theme_classic()+theme(axis.text.x=element_blank(),
                            axis.title.x=element_blank(),
                            axis.text.y=element_text(size=16,color="black"),
                            axis.title=element_text(size=16,color="black"),
                            legend.text=element_text(size=16),
                            legend.title=element_text(size=16))
  ),
  set_sizes=(
    upset_set_size(
      geom=geom_bar(
        aes(fill=cohort),
        width=0.8
      ))
  )+
    scale_fill_manual(values=c("ACC"=c25[1],
                               "BLCA"=c25[2],"LGG"=c25[3],
                               "BRCA"=c25[4],"CHOL"=c25[5],
                               "CRC"=c25[27],
                               "ESCA"=c25[6],"GBM"=c25[7],"HNSC"=c25[8],
                               "KICH"=c25[9],
                               "KIRC"=c25[10],"KIRP"=c25[11],"LIHC"=c25[12],
                               "LUAD"=c25[13],"LUSC"=c25[14],
                               "DLBC"=c25[15],"MESO"=c25[16],"PAAD"=c25[17],
                               "PCPG"=c25[18],"SARC"=c25[19],
                               "SKCM"=c25[20],"PRAD"=c25[21],"STAD"=c25[22],
                               "TGCT"=c25[23],"THYM"=c25[24],
                               "THCA"=c25[25],"UVM"=c25[26]),
                      guide="none")+
    theme(
          axis.text.x=element_text(size=10,color="black"),
          axis.title.x=element_text(size=10,color="black")),
  width_ratio=0.1,
  themes=upset_default_themes(text=element_text(size=16,color="black"))
)
ggsave("/czlab/mleventh/plots/male_taxonomy_upset_nonull_review.pdf",width=15,height=7)
ggsave("/czlab/mleventh/plots/male_taxonomy_upset_nonull_review.png",width=15,height=7)

## noWGD
ComplexUpset::upset(
  male.mat[male.mat$ploidy<=2.5,],
  groups,
  max_size=1000,
  base_annotations=list(
    'Intersection size'=intersection_size(
      counts=FALSE,
      mapping=aes(fill=cohort))+
      scale_fill_manual(values=c("ACC"=c25[1],
                                 "BLCA"=c25[2],"LGG"=c25[3],
                                 "BRCA"=c25[4],"CHOL"=c25[5],
                                 "CRC"=c25[27],
                                 "ESCA"=c25[6],"GBM"=c25[7],"HNSC"=c25[8],
                                 "KICH"=c25[9],
                                 "KIRC"=c25[10],"KIRP"=c25[11],"LIHC"=c25[12],
                                 "LUAD"=c25[13],"LUSC"=c25[14],
                                 "DLBC"=c25[15],"MESO"=c25[16],"PAAD"=c25[17],
                                 "PCPG"=c25[18],"SARC"=c25[19],
                                 "SKCM"=c25[20],"PRAD"=c25[21],"STAD"=c25[22],
                                 "TGCT"=c25[23],"THYM"=c25[24],
                                 "THCA"=c25[25],"UVM"=c25[26])
      )+theme_classic()+theme(axis.text.x=element_blank(),
                              axis.title.x=element_blank(),
                              axis.text.y=element_text(size=16,color="black"),
                              axis.title=element_text(size=16,color="black"),
                              legend.text=element_text(size=16),
                              legend.title=element_text(size=16))
  ),
  set_sizes=(
    upset_set_size(
      geom=geom_bar(
        aes(fill=cohort),
        width=0.8
      ))
  )+
    scale_fill_manual(values=c("ACC"=c25[1],
                               "BLCA"=c25[2],"LGG"=c25[3],
                               "BRCA"=c25[4],"CHOL"=c25[5],
                               "CRC"=c25[27],
                               "ESCA"=c25[6],"GBM"=c25[7],"HNSC"=c25[8],
                               "KICH"=c25[9],
                               "KIRC"=c25[10],"KIRP"=c25[11],"LIHC"=c25[12],
                               "LUAD"=c25[13],"LUSC"=c25[14],
                               "DLBC"=c25[15],"MESO"=c25[16],"PAAD"=c25[17],
                               "PCPG"=c25[18],"SARC"=c25[19],
                               "SKCM"=c25[20],"PRAD"=c25[21],"STAD"=c25[22],
                               "TGCT"=c25[23],"THYM"=c25[24],
                               "THCA"=c25[25],"UVM"=c25[26]),
                      guide="none")+
    theme(
      axis.text.x=element_text(size=10,color="black"),
      axis.title.x=element_text(size=10,color="black")),
  width_ratio=0.1,
  themes=upset_default_themes(text=element_text(size=16,color="black"))
)
ggsave("/czlab/mleventh/plots/male_taxonomy_upset_nowgd_nonull_review.pdf",width=20,height=7)
ggsave("/czlab/mleventh/plots/male_taxonomy_upset_nowgd_nonull_review.png",width=20,height=7)


## female
male.mat<-assignment.table[gsub("-[0-9A-Z]+$",
                                "",assignment.table$sample)%in%
                             participant.tables$submitter_id[
                               participant.tables$gender%in%c("female")],]

groups<-colnames(assignment.table)[!grepl("sample|cohort|ploidy",
                                          colnames(assignment.table))]
male.mat$`Segmental Xa gain`[male.mat$`Gain of Xa`==1|
                               male.mat$`Arm-level Xa gain`==1]<-0
male.mat$`Arm-level Xa gain`[male.mat$`Gain of Xa`==1]<-0
male.mat$`Segmental Xa loss`[male.mat$`Loss of Xa`==1|
                               male.mat$`Arm-level Xa loss`==1]<-0
male.mat$`Arm-level Xi loss`[male.mat$`Loss of Xa`==1]<-0

male.mat$`Segmental Xi gain`[male.mat$`Gain of Xi`==1|
                               male.mat$`Arm-level Xi gain`==1]<-0
male.mat$`Arm-level Xi gain`[male.mat$`Gain of Xi`==1]<-0
male.mat$`Segmental Xi loss`[male.mat$`Loss of Xi`==1|
                               male.mat$`Arm-level Xi loss`==1]<-0
male.mat$`Arm-level Xi loss`[male.mat$`Loss of Xi`==1]<-0

male.mat$cohort<-gsub("_inocras","",male.mat$cohort)

c25 <- c(
  "dodgerblue2", "#E31A1C", # red
  "green4",
  "#6A3D9A", # purple
  "#FF7F00", # orange
  "deeppink1", "gold1",
  "skyblue2", "#FB9A99", # lt pink
  "palegreen2",
  "#CAB2D6", # lt purple
  "#FDBF6F", # lt orange
  "gray70", "khaki2",
  "maroon", "orchid1", "black", "blue1", "steelblue4",
  "darkturquoise", "green1", "yellow4", "yellow3",
  "darkorange4", "brown","#1F77B4", "#9edae5","#8c564b","#17becf",
  "#f7b6d2","#ff7f0e","#9467bd","#e377c2","#7f7f7f","#bcbd22"
)

ComplexUpset::upset(
  male.mat,
  groups,
  max_size=1000,
  base_annotations=list(
    'Intersection size'=intersection_size(
      counts=FALSE,
      mapping=aes(fill=cohort))+
      scale_fill_manual(values=c("ACC"=c25[1],
                                 "BLCA"=c25[2],"LGG"=c25[3],
                                 "BRCA"=c25[4],"CHOL"=c25[5],
                                 "CRC"=c25[27],"CESC"=c25[31],
                                 "ESCA"=c25[6],"GBM"=c25[7],"HNSC"=c25[8],
                                 "KICH"=c25[9],
                                 "KIRC"=c25[10],"KIRP"=c25[11],"LIHC"=c25[12],
                                 "LUAD"=c25[13],"LUSC"=c25[14],
                                 "DLBC"=c25[15],"MESO"=c25[16],"PAAD"=c25[17],
                                 "PCPG"=c25[18],"SARC"=c25[19],
                                 "SKCM"=c25[20],#"PRAD"=c25[21],
                                 "STAD"=c25[22],
                                 #"TGCT"=c25[23],
                                 "THYM"=c25[24],
                                 "THCA"=c25[25],"UVM"=c25[26],
                                 "BRCA"=c25[27],"OV"=c25[28],
                                 "UCS"=c25[29],"UCEC"=c25[30])
      )+theme_classic()+theme(axis.text.x=element_blank(),
                              axis.title.x=element_blank(),
                              axis.text.y=element_text(size=16,color="black"),
                              axis.title=element_text(size=16,color="black"),
                              legend.text=element_text(size=16),
                              legend.title=element_text(size=16))
  ),
  set_sizes=(
    upset_set_size(
      geom=geom_bar(
        aes(fill=cohort),
        width=0.8
      ))
  )+
    scale_fill_manual(values=c("ACC"=c25[1],
                               "BLCA"=c25[2],"LGG"=c25[3],
                               "BRCA"=c25[4],"CHOL"=c25[5],
                               "CRC"=c25[27],
                               "ESCA"=c25[6],"GBM"=c25[7],"HNSC"=c25[8],
                               "KICH"=c25[9],
                               "KIRC"=c25[10],"KIRP"=c25[11],"LIHC"=c25[12],
                               "LUAD"=c25[13],"LUSC"=c25[14],
                               "DLBC"=c25[15],"MESO"=c25[16],"PAAD"=c25[17],
                               "PCPG"=c25[18],"SARC"=c25[19],
                               "SKCM"=c25[20],#"PRAD"=c25[21],
                               "STAD"=c25[22],
                               #"TGCT"=c25[23],
                               "THYM"=c25[24],
                               "THCA"=c25[25],"UVM"=c25[26],
                               "BRCA"=c25[28],"OV"=c25[29],
                               "UCS"=c25[30],"UCEC"=c25[31]),
                      guide="none")+
    theme(
      axis.text.x=element_text(size=10,color="black"),
      axis.title.x=element_text(size=10,color="black")),
  width_ratio=0.1,
  themes=upset_default_themes(text=element_text(size=16,color="black"))
)
ggsave("/czlab/mleventh/plots/female_taxonomy_upset_nonull.pdf",width=15,height=7)
ggsave("/czlab/mleventh/plots/female_taxonomy_upset_nonull.png",width=15,height=7)

## noWGD
ComplexUpset::upset(
  male.mat[male.mat$ploidy<=2.5],
  groups,
  max_size=1000,
  base_annotations=list(
    'Intersection size'=intersection_size(
      counts=FALSE,
      mapping=aes(fill=cohort))+
      scale_fill_manual(values=c("ACC"=c25[1],
                                 "BLCA"=c25[2],"LGG"=c25[3],
                                 "BRCA"=c25[4],"CHOL"=c25[5],
                                 "CRC"=c25[27],
                                 "ESCA"=c25[6],"GBM"=c25[7],"HNSC"=c25[8],
                                 "KICH"=c25[9],
                                 "KIRC"=c25[10],"KIRP"=c25[11],"LIHC"=c25[12],
                                 "LUAD"=c25[13],"LUSC"=c25[14],
                                 "DLBC"=c25[15],"MESO"=c25[16],"PAAD"=c25[17],
                                 "PCPG"=c25[18],"SARC"=c25[19],
                                 "SKCM"=c25[20],#"PRAD"=c25[21],
                                 "STAD"=c25[22],
                                 #"TGCT"=c25[23],
                                 "THYM"=c25[24],
                                 "THCA"=c25[25],"UVM"=c25[26],
                                 "BRCA"=c25[27],"OV"=c25[28],
                                 "UCS"=c25[29],"UCEC"=c25[30])
      )+theme_classic()+theme(axis.text.x=element_blank(),
                              axis.title.x=element_blank(),
                              axis.text.y=element_text(size=16,color="black"),
                              axis.title=element_text(size=16,color="black"),
                              legend.text=element_text(size=16),
                              legend.title=element_text(size=16))
  ),
  set_sizes=(
    upset_set_size(
      geom=geom_bar(
        aes(fill=cohort),
        width=0.8
      ))
  )+
    scale_fill_manual(values=c("ACC"=c25[1],
                               "BLCA"=c25[2],"LGG"=c25[3],
                               "BRCA"=c25[4],"CHOL"=c25[5],
                               "CRC"=c25[27],
                               "ESCA"=c25[6],"GBM"=c25[7],"HNSC"=c25[8],
                               "KICH"=c25[9],
                               "KIRC"=c25[10],"KIRP"=c25[11],"LIHC"=c25[12],
                               "LUAD"=c25[13],"LUSC"=c25[14],
                               "DLBC"=c25[15],"MESO"=c25[16],"PAAD"=c25[17],
                               "PCPG"=c25[18],"SARC"=c25[19],
                               "SKCM"=c25[20],#"PRAD"=c25[21],
                               "STAD"=c25[22],
                               #"TGCT"=c25[23],
                               "THYM"=c25[24],
                               "THCA"=c25[25],"UVM"=c25[26],
                               "BRCA"=c25[28],"OV"=c25[29],
                               "UCS"=c25[30],"UCEC"=c25[31]),
                      guide="none")+
    theme(
      axis.text.x=element_text(size=10,color="black"),
      axis.title.x=element_text(size=10,color="black")),
  width_ratio=0.1,
  themes=upset_default_themes(text=element_text(size=16,color="black"))
)
ggsave("/czlab/mleventh/plots/female_taxonomy_upset_nowgd_nonull.pdf",width=20,height=7)
ggsave("/czlab/mleventh/plots/female_taxonomy_upset_nowgd_nonull.png",width=20,height=7)

male.mat<-assignment.table[gsub("-[0-9A-Z]+$",
                                "",assignment.table$sample)%in%
                             participant.tables$submitter_id[
                               participant.tables$gender%in%c("female")],]

male.mat$`Segmental Xa gain`[male.mat$`Gain of Xa`==1|
                               male.mat$`Arm-level Xa gain`==1]<-0
male.mat$`Arm-level Xa gain`[male.mat$`Gain of Xa`==1]<-0
male.mat$`Segmental Xa loss`[male.mat$`Loss of Xa`==1|
                               male.mat$`Arm-level Xa loss`==1]<-0
male.mat$`Arm-level Xa loss`[male.mat$`Loss of Xa`==1]<-0

male.mat$`Segmental Xi gain`[male.mat$`Gain of Xi`==1|
                               male.mat$`Arm-level Xi gain`==1]<-0
male.mat$`Arm-level Xi gain`[male.mat$`Gain of Xi`==1]<-0
male.mat$`Segmental Xi loss`[male.mat$`Loss of Xi`==1|
                               male.mat$`Arm-level Xi loss`==1]<-0
male.mat$`Arm-level Xi loss`[male.mat$`Loss of Xi`==1]<-0

male.mat$category<-"No loss or gain of X"
male.mat$category[male.mat$`Loss of Xa`==1]<-"Loss of Xa"
male.mat$category[male.mat$`Gain of Xa`==1]<-"Gain of Xa"
male.mat$category[male.mat$`Arm-level Xa gain`==1]<-"Arm-level Xa gain"
male.mat$category[male.mat$`Arm-level Xa loss`==1]<-"Arm-level Xa loss"
male.mat$category[male.mat$`Segmental Xa gain`==1]<-"Segmental Xa gain"
male.mat$category[male.mat$`Segmental Xa loss`==1]<-"Segmental Xa loss"
male.mat$category[male.mat$`Segmental Xa loss`==1&
                    male.mat$`Segmental Xa gain`==1]<-"Segmental Xa loss and Segmental Xa gain"
male.mat$number_of_doublings<-"No WGD"
male.mat$number_of_doublings[male.mat$ploidy>=2.5]<-"WGD"

sample.table.plot<-male.mat
sample.table.plot[,"ratio_count":=.N,by=c("category","number_of_doublings",
                                          "cohort")]
sample.table.plot[,"total_counts":=.N,by=c("number_of_doublings",
                                           "cohort")]
sample.table.plot$proportion<-sample.table.plot$ratio_count/sample.table.plot$total_counts

plot.dat<-sample.table.plot[!duplicated(
  sample.table.plot[,c("category","number_of_doublings","cohort")])]

plot.dat$group<-gsub(" and","\nand",plot.dat$category)
plot.dat$cohort<-gsub("_inocras","",plot.dat$cohort)

# plot.dat$cohort<-gsub("OV","Ovarian",plot.dat$cohort)
# plot.dat$cohort<-gsub("BRCA","Breast",plot.dat$cohort)
# plot.dat$cohort<-gsub("GBM","Glioblastoma",plot.dat$cohort)
# plot.dat$cohort<-gsub("UVM","Uveal melanoma",plot.dat$cohort)
# plot.dat$group<-factor(plot.dat$group,
#                        levels=c("4:0","3:1","2:2","2:1","2:0",
#                                 "1:2","1:0","1:1"))
# plot.dat$chromosome<-factor(plot.dat$chromosome,
#                             levels=c(seq(1,22),"X"))

plot.dat$group<-factor(plot.dat$group,levels=c("Segmental Xa gain",
                                               "Segmental Xa loss",
                                               "Segmental Xa loss\nand Segmental Xa gain",
                                               "Arm-level Xa gain",
                                               "Arm-level Xa loss",
                                               "Gain of Xa",
                                               "Loss of Xa","No loss or gain of X"))
# c25 <- c(
#   "dodgerblue2", "#E31A1C", # red
#   "green4",
#   "#6A3D9A", # purple
#   "#FF7F00", # orange
#   "deeppink1", "gold1",
#   "skyblue2", "#FB9A99", # lt pink
#   "palegreen2",
#   "#CAB2D6", # lt purple
#   "#FDBF6F", # lt orange
#   "gray70", "black","khaki2",
#   "maroon", "orchid1", "blue1", "steelblue4",
#   "darkturquoise", "green1", "yellow4", "yellow3",
#   "darkorange4", "brown","#1F77B4", "#9edae5","#8c564b","#17becf",
#   "#f7b6d2","#ff7f0e","#9467bd","#e377c2","#7f7f7f","#bcbd22"
# )

c25 <- c(
  "#E31A1C","dodgerblue2",  # red
  "maroon",
  "#FF7F00",
  "#6A3D9A", # purple
   # orange
  "deeppink1","gold1","black"
)

ggplot(plot.dat, aes(fill=group, 
                     y=proportion, 
                     x=number_of_doublings)) + 
  geom_bar(position="stack", stat="identity") +
  facet_wrap(~cohort)+
  theme_classic()+
  scale_fill_manual("copy number alteration",
                    values=c25[1:length(unique(plot.dat$group))])+
  # scale_fill_manual("Xa:Xi ratio",
  #                   breaks = c("1:1","1:0","1:2",
  #                              "2:0","2:1","2:2","3:1","4:0"),
  #                   values = c("#1F77B4", "#FF7F0E","#8c564b","#17becf",
  #                              "#f7b6d2","#bcbd22","#7f7f7f","#9edae5"))+
  theme(axis.text.x=element_text(size=16,color="black",
                                 angle=75,hjust=1),
        axis.text.y=element_text(size=16,color="black"),
        axis.title=element_text(size=16,color="black"),
        legend.text=element_text(size=16),
        legend.title=element_text(size=16),
        strip.text=element_text(size=16),
        strip.background = element_blank())+
  ylab('Proportion of tumors')+
  xlab('Whole genome doubling status')
ggsave(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/CN_ratios_by_wgd_binary_Xi_Xa_all_cohorts_female_reploid_recolor_empirical_xa_review_OV.pdf"),
       width=13,height=13)
ggsave(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/CN_ratios_by_wgd_binary_Xi_Xa_all_cohorts_female_reploid_recolor_empirical_xa_review_OV.png"),
       width=13,height=13)

male.mat<-assignment.table[gsub("-[0-9A-Z]+$",
                                "",assignment.table$sample)%in%
                             participant.tables$submitter_id[
                               participant.tables$gender%in%c("female")],]
male.mat$`Loss of Xa`[male.mat$sample%in%c("TCGA-31-1950-01A")]<-0
male.mat$`Loss of Xi`[male.mat$sample%in%c("TCGA-31-1950-01A")]<-1
male.mat$`Loss of Xa`[male.mat$sample%in%c("TCGA-BJ-A28W-01A")]<-0
male.mat$`Loss of Xi`[male.mat$sample%in%c("TCGA-BJ-A28W-01A")]<-1

male.mat$`Segmental Xa gain`[male.mat$`Gain of Xa`==1|
                               male.mat$`Arm-level Xa gain`==1]<-0
male.mat$`Arm-level Xa gain`[male.mat$`Gain of Xa`==1]<-0
male.mat$`Segmental Xa loss`[male.mat$`Loss of Xa`==1|
                               male.mat$`Arm-level Xa loss`==1]<-0
male.mat$`Arm-level Xa loss`[male.mat$`Loss of Xa`==1]<-0

male.mat$`Segmental Xi gain`[male.mat$`Gain of Xi`==1|
                               male.mat$`Arm-level Xi gain`==1]<-0
male.mat$`Arm-level Xi gain`[male.mat$`Gain of Xi`==1]<-0
male.mat$`Segmental Xi loss`[male.mat$`Loss of Xi`==1|
                               male.mat$`Arm-level Xi loss`==1]<-0
male.mat$`Arm-level Xi loss`[male.mat$`Loss of Xi`==1]<-0

male.mat$category<-"No loss or gain of X"
male.mat$category[male.mat$`Loss of Xa`==1]<-"Loss of Xa"
male.mat$category[male.mat$`Gain of Xa`==1]<-"Gain of Xa"
male.mat$category[male.mat$`Arm-level Xa gain`==1]<-"Arm-level Xa gain"
male.mat$category[male.mat$`Arm-level Xa loss`==1]<-"Arm-level Xa loss"
male.mat$category[male.mat$`Segmental Xa gain`==1]<-"Segmental Xa gain"
male.mat$category[male.mat$`Segmental Xa loss`==1]<-"Segmental Xa loss"
male.mat$category[male.mat$`Segmental Xa loss`==1&
                    male.mat$`Segmental Xa gain`==1]<-"Segmental Xa loss and Segmental Xa gain"
# male.mat$category[male.mat$`Homozygous deletion`==1]<-"Homozygous deletion"
# male.mat$category[male.mat$`Homozygous gain`]<-"Homozygous gain"
male.mat$number_of_doublings<-"No WGD"
male.mat$number_of_doublings[male.mat$ploidy>=2.5]<-"WGD"

sample.table.plot<-male.mat
sample.table.plot[,"ratio_count":=.N,by=c("category","number_of_doublings",
                                          "cohort")]
sample.table.plot[,"total_counts":=.N,by=c("number_of_doublings",
                                           "cohort")]
sample.table.plot$proportion<-sample.table.plot$ratio_count/sample.table.plot$total_counts

plot.dat<-sample.table.plot[!duplicated(
  sample.table.plot[,c("category","number_of_doublings","cohort")])]

plot.dat$group<-gsub(" and","\nand",plot.dat$category)
plot.dat$cohort<-gsub("_inocras","",plot.dat$cohort)

# plot.dat$cohort<-gsub("OV","Ovarian",plot.dat$cohort)
# plot.dat$cohort<-gsub("BRCA","Breast",plot.dat$cohort)
# plot.dat$cohort<-gsub("GBM","Glioblastoma",plot.dat$cohort)
# plot.dat$cohort<-gsub("UVM","Uveal melanoma",plot.dat$cohort)
# plot.dat$group<-factor(plot.dat$group,
#                        levels=c("4:0","3:1","2:2","2:1","2:0",
#                                 "1:2","1:0","1:1"))
# plot.dat$chromosome<-factor(plot.dat$chromosome,
#                             levels=c(seq(1,22),"X"))

plot.dat$group<-factor(plot.dat$group,levels=c("Segmental Xa gain",
                                               "Segmental Xa loss",
                                               "Segmental Xa loss\nand Segmental Xa gain",
                                               "Arm-level Xa gain",
                                               "Arm-level Xa loss",
                                               "Gain of Xa",
                                               "Loss of Xa","Homozygous deletion",
                                               "Homozygous gain","No loss or gain of X"))
# c25 <- c(
#   "dodgerblue2", "#E31A1C", # red
#   "green4",
#   "#6A3D9A", # purple
#   "#FF7F00", # orange
#   "deeppink1", "gold1",
#   "skyblue2", "#FB9A99", # lt pink
#   "palegreen2",
#   "#CAB2D6", # lt purple
#   "#FDBF6F", # lt orange
#   "gray70", "black","khaki2",
#   "maroon", "orchid1", "blue1", "steelblue4",
#   "darkturquoise", "green1", "yellow4", "yellow3",
#   "darkorange4", "brown","#1F77B4", "#9edae5","#8c564b","#17becf",
#   "#f7b6d2","#ff7f0e","#9467bd","#e377c2","#7f7f7f","#bcbd22"
# )

# c25 <- c(
#    "#E31A1C","dodgerblue2", # red
#   "maroon",
#   "#FF7F00",
#   "#6A3D9A", # purple
#    # orange
#   "deeppink1","skyblue2","orchid2","black"
# )

c25 <- c(
  "#E31A1C","dodgerblue2", # red
  "maroon",
  "#FF7F00",
  "#6A3D9A", # purple
  # orange
  "deeppink1",#"gold",
  "skyblue2","orchid2","black"
)

c25 <- c(
  "#E31A1C","dodgerblue2", # red
  "maroon",
  "#FF7F00",
  "#6A3D9A", # purple
  # orange
  "deeppink1",#"gold",
  "gold1","black"
)

ggplot(plot.dat, aes(fill=group, 
                     y=proportion, 
                     x=number_of_doublings)) + 
  geom_bar(position="stack", stat="identity") +
  facet_wrap(~cohort)+
  theme_classic()+
  scale_fill_manual("copy number alteration",
                    values=c25[1:length(unique(plot.dat$group))])+
  # scale_fill_manual("Xa:Xi ratio",
  #                   breaks = c("1:1","1:0","1:2",
  #                              "2:0","2:1","2:2","3:1","4:0"),
  #                   values = c("#1F77B4", "#FF7F0E","#8c564b","#17becf",
  #                              "#f7b6d2","#bcbd22","#7f7f7f","#9edae5"))+
  theme(axis.text.x=element_text(size=16,color="black",
                                 angle=75,hjust=1),
        axis.text.y=element_text(size=16,color="black"),
        axis.title=element_text(size=16,color="black"),
        legend.text=element_text(size=16),
        legend.title=element_text(size=16),
        strip.text=element_text(size=16),
        strip.background = element_blank())+
  ylab('Proportion of tumors')+
  xlab('Whole genome doubling status')
ggsave(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/CN_ratios_by_wgd_binary_Xi_Xa_all_cohorts_female_reploid_recolor_empirical_xa_review_OV_loss.pdf"),
       width=13,height=13)
ggsave(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/CN_ratios_by_wgd_binary_Xi_Xa_all_cohorts_female_reploid_recolor_empirical_xa_review_OV_loss.png"),
       width=13,height=13)

## split out the female-specific tumors
ggplot(plot.dat[!plot.dat$cohort%in%c("OV","UCEC","UCS","CESC")], aes(fill=group, 
                                                           y=proportion, 
                                                           x=number_of_doublings)) + 
  geom_bar(position="stack", stat="identity") +
  facet_wrap(~cohort)+
  theme_classic()+
  scale_fill_manual("copy number alteration",
                    values=c25[1:length(unique(plot.dat$group))])+
  # scale_fill_manual("Xa:Xi ratio",
  #                   breaks = c("1:1","1:0","1:2",
  #                              "2:0","2:1","2:2","3:1","4:0"),
  #                   values = c("#1F77B4", "#FF7F0E","#8c564b","#17becf",
  #                              "#f7b6d2","#bcbd22","#7f7f7f","#9edae5"))+
  theme(axis.text.x=element_text(size=16,color="black",
                                 angle=75,hjust=1),
        axis.text.y=element_text(size=16,color="black"),
        axis.title=element_text(size=16,color="black"),
        legend.text=element_text(size=16),
        legend.title=element_text(size=16),
        strip.text=element_text(size=16),
        strip.background = element_blank())+
  ylab('Proportion of tumors')+
  xlab('Whole genome doubling status')
ggsave(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/CN_ratios_by_wgd_binary_Xi_Xa_all_cohorts_female_reploid_recolor_empirical_xa_review_OV_loss_shared.pdf"),
       width=13,height=13)
ggsave(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/CN_ratios_by_wgd_binary_Xi_Xa_all_cohorts_female_reploid_recolor_empirical_xa_review_OV_loss_shared.png"),
       width=13,height=13)

ggplot(plot.dat[plot.dat$cohort%in%c("OV","UCEC","UCS","CESC")], aes(fill=group, 
                                                          y=proportion, 
                                                          x=number_of_doublings)) + 
  geom_bar(position="stack", stat="identity") +
  facet_wrap(~cohort)+
  theme_classic()+
  scale_fill_manual("copy number alteration",
                    values=c25[1:length(unique(plot.dat$group))])+
  # scale_fill_manual("Xa:Xi ratio",
  #                   breaks = c("1:1","1:0","1:2",
  #                              "2:0","2:1","2:2","3:1","4:0"),
  #                   values = c("#1F77B4", "#FF7F0E","#8c564b","#17becf",
  #                              "#f7b6d2","#bcbd22","#7f7f7f","#9edae5"))+
  theme(axis.text.x=element_text(size=16,color="black",
                                 angle=75,hjust=1),
        axis.text.y=element_text(size=16,color="black"),
        axis.title=element_text(size=16,color="black"),
        legend.text=element_text(size=16),
        legend.title=element_text(size=16),
        strip.text=element_text(size=16),
        strip.background = element_blank())+
  ylab('Proportion of tumors')+
  xlab('Whole genome doubling status')
ggsave(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/CN_ratios_by_wgd_binary_Xi_Xa_all_cohorts_female_reploid_recolor_empirical_xa_review_OV_loss_femaleonly.pdf"),
       width=13,height=13)
ggsave(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/CN_ratios_by_wgd_binary_Xi_Xa_all_cohorts_female_reploid_recolor_empirical_xa_review_OV_loss_femaleonly.png"),
       width=13,height=13)

## male prop mat
male.mat<-assignment.table[gsub("-[0-9A-Z]+$",
                                "",assignment.table$sample)%in%
                             participant.tables$submitter_id[
                               participant.tables$gender%in%c("male")],]

male.mat$`Segmental Xa gain`[male.mat$`Gain of Xa`==1|
                               male.mat$`Arm-level Xa gain`==1]<-0
male.mat$`Arm-level Xa gain`[male.mat$`Gain of Xa`==1]<-0
male.mat$`Segmental Xa loss`[male.mat$`Loss of Xa`==1|
                               male.mat$`Arm-level Xa loss`==1]<-0
male.mat$`Arm-level Xa loss`[male.mat$`Loss of Xa`==1]<-0

male.mat$`Segmental Xi gain`[male.mat$`Gain of Xi`==1|
                               male.mat$`Arm-level Xi gain`==1]<-0
male.mat$`Arm-level Xi gain`[male.mat$`Gain of Xi`==1]<-0
male.mat$`Segmental Xi loss`[male.mat$`Loss of Xi`==1|
                               male.mat$`Arm-level Xi loss`==1]<-0
male.mat$`Arm-level Xi loss`[male.mat$`Loss of Xi`==1]<-0

male.mat$category<-"No loss or gain of X"
male.mat$category[male.mat$`Loss of Xa`==1]<-"Loss of Xa"
male.mat$category[male.mat$`Gain of Xa`==1]<-"Gain of Xa"
male.mat$category[male.mat$`Arm-level Xa gain`==1]<-"Arm-level Xa gain"
male.mat$category[male.mat$`Arm-level Xa loss`==1]<-"Arm-level Xa loss"
male.mat$category[male.mat$`Segmental Xa gain`==1]<-"Segmental Xa gain"
male.mat$category[male.mat$`Segmental Xa loss`==1]<-"Segmental Xa loss"
male.mat$category[male.mat$`Segmental Xa loss`==1&
                    male.mat$`Segmental Xa gain`==1]<-"Segmental Xa loss and Segmental Xa gain"
male.mat$number_of_doublings<-"No WGD"
male.mat$number_of_doublings[male.mat$ploidy>=2.5]<-"WGD"

sample.table.plot<-male.mat
sample.table.plot[,"ratio_count":=.N,by=c("category","number_of_doublings",
                                          "cohort")]
sample.table.plot[,"total_counts":=.N,by=c("number_of_doublings",
                                           "cohort")]
sample.table.plot$proportion<-sample.table.plot$ratio_count/sample.table.plot$total_counts

plot.dat<-sample.table.plot[!duplicated(
  sample.table.plot[,c("category","number_of_doublings","cohort")])]

plot.dat$group<-gsub(" and","\nand",plot.dat$category)
plot.dat$cohort<-gsub("_inocras","",plot.dat$cohort)

# plot.dat$cohort<-gsub("OV","Ovarian",plot.dat$cohort)
# plot.dat$cohort<-gsub("BRCA","Breast",plot.dat$cohort)
# plot.dat$cohort<-gsub("GBM","Glioblastoma",plot.dat$cohort)
# plot.dat$cohort<-gsub("UVM","Uveal melanoma",plot.dat$cohort)
# plot.dat$group<-factor(plot.dat$group,
#                        levels=c("4:0","3:1","2:2","2:1","2:0",
#                                 "1:2","1:0","1:1"))
# plot.dat$chromosome<-factor(plot.dat$chromosome,
#                             levels=c(seq(1,22),"X"))

plot.dat$group<-factor(plot.dat$group,levels=c("Segmental Xa gain",
                                               "Segmental Xa loss",
                                               "Segmental Xa loss\nand Segmental Xa gain",
                                               "Arm-level Xa gain",
                                               "Arm-level Xa loss",
                                               "Gain of Xa",
                                               "Loss of Xa","No loss or gain of X"))
# c25 <- c(
#   "dodgerblue2", "#E31A1C", # red
#   "green4",
#   "#6A3D9A", # purple
#   "#FF7F00", # orange
#   "deeppink1", "gold1",
#   "skyblue2", "#FB9A99", # lt pink
#   "palegreen2",
#   "#CAB2D6", # lt purple
#   "#FDBF6F", # lt orange
#   "gray70", "black","khaki2",
#   "maroon", "orchid1", "blue1", "steelblue4",
#   "darkturquoise", "green1", "yellow4", "yellow3",
#   "darkorange4", "brown","#1F77B4", "#9edae5","#8c564b","#17becf",
#   "#f7b6d2","#ff7f0e","#9467bd","#e377c2","#7f7f7f","#bcbd22"
# )

c25 <- c(
  "#E31A1C","dodgerblue2",  # red
  "maroon",
  "#FF7F00",
  "#6A3D9A",
  # orange
  "deeppink1","gold1","black"
)

ggplot(plot.dat, aes(fill=group, 
                     y=proportion, 
                     x=number_of_doublings)) + 
  geom_bar(position="stack", stat="identity") +
  facet_wrap(~cohort)+
  theme_classic()+
  scale_fill_manual("copy number alteration",
                    values=c25[1:length(unique(plot.dat$group))])+
  # scale_fill_manual("Xa:Xi ratio",
  #                   breaks = c("1:1","1:0","1:2",
  #                              "2:0","2:1","2:2","3:1","4:0"),
  #                   values = c("#1F77B4", "#FF7F0E","#8c564b","#17becf",
  #                              "#f7b6d2","#bcbd22","#7f7f7f","#9edae5"))+
  theme(axis.text.x=element_text(size=16,color="black",
                                 angle=75,hjust=1),
        axis.text.y=element_text(size=16,color="black"),
        axis.title=element_text(size=16,color="black"),
        legend.text=element_text(size=16),
        legend.title=element_text(size=16),
        strip.text=element_text(size=16),
        strip.background = element_blank())+
  ylab('Proportion of tumors')+
  xlab('Whole genome doubling status')
ggsave(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/CN_ratios_by_wgd_binary_Xi_Xa_all_cohorts_male_reploid_recolor_empirical_xa_review_OV_loss.pdf"),
       width=13,height=13)
ggsave(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/CN_ratios_by_wgd_binary_Xi_Xa_all_cohorts_male_reploid_recolor_empirical_xa_review_OV_loss.png"),
       width=13,height=13)

## split out the male-specific tumors
ggplot(plot.dat[!plot.dat$cohort%in%c("PRAD","TGCT")], aes(fill=group, 
                     y=proportion, 
                     x=number_of_doublings)) + 
  geom_bar(position="stack", stat="identity") +
  facet_wrap(~cohort)+
  theme_classic()+
  scale_fill_manual("copy number alteration",
                    values=c25[1:length(unique(plot.dat$group))])+
  # scale_fill_manual("Xa:Xi ratio",
  #                   breaks = c("1:1","1:0","1:2",
  #                              "2:0","2:1","2:2","3:1","4:0"),
  #                   values = c("#1F77B4", "#FF7F0E","#8c564b","#17becf",
  #                              "#f7b6d2","#bcbd22","#7f7f7f","#9edae5"))+
  theme(axis.text.x=element_text(size=16,color="black",
                                 angle=75,hjust=1),
        axis.text.y=element_text(size=16,color="black"),
        axis.title=element_text(size=16,color="black"),
        legend.text=element_text(size=16),
        legend.title=element_text(size=16),
        strip.text=element_text(size=16),
        strip.background = element_blank())+
  ylab('Proportion of tumors')+
  xlab('Whole genome doubling status')
ggsave(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/CN_ratios_by_wgd_binary_Xi_Xa_all_cohorts_male_reploid_recolor_empirical_xa_review_OV_loss_shared.pdf"),
       width=13,height=13)
ggsave(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/CN_ratios_by_wgd_binary_Xi_Xa_all_cohorts_male_reploid_recolor_empirical_xa_review_OV_loss_shared.png"),
       width=13,height=13)

c25 <- c(
  "#E31A1C","dodgerblue2",  # red
  "maroon",
  "#FF7F00",
  # orange
  "deeppink1","black"
)

ggplot(plot.dat[plot.dat$cohort%in%c("PRAD","TGCT")], aes(fill=group, 
                     y=proportion, 
                     x=number_of_doublings)) + 
  geom_bar(position="stack", stat="identity") +
  facet_wrap(~cohort)+
  theme_classic()+
  scale_fill_manual("copy number alteration",
                    values=c25[1:length(unique(plot.dat$group))])+
  # scale_fill_manual("Xa:Xi ratio",
  #                   breaks = c("1:1","1:0","1:2",
  #                              "2:0","2:1","2:2","3:1","4:0"),
  #                   values = c("#1F77B4", "#FF7F0E","#8c564b","#17becf",
  #                              "#f7b6d2","#bcbd22","#7f7f7f","#9edae5"))+
  theme(axis.text.x=element_text(size=16,color="black",
                                 angle=75,hjust=1),
        axis.text.y=element_text(size=16,color="black"),
        axis.title=element_text(size=16,color="black"),
        legend.text=element_text(size=16),
        legend.title=element_text(size=16),
        strip.text=element_text(size=16),
        strip.background = element_blank())+
  ylab('Proportion of tumors')+
  xlab('Whole genome doubling status')
ggsave(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/CN_ratios_by_wgd_binary_Xi_Xa_all_cohorts_male_reploid_recolor_empirical_xa_review_OV_loss_maleonly.pdf"),
       width=13,height=13)
ggsave(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/CN_ratios_by_wgd_binary_Xi_Xa_all_cohorts_male_reploid_recolor_empirical_xa_review_OV_loss_maleonly.png"),
       width=13,height=13)


## finally, Xi
male.mat<-assignment.table[gsub("-[0-9A-Z]+$",
                                "",assignment.table$sample)%in%
                             participant.tables$submitter_id[
                               participant.tables$gender%in%c("female")],]
male.mat$`Loss of Xa`[male.mat$sample%in%c("TCGA-31-1950-01A")]<-0
male.mat$`Loss of Xi`[male.mat$sample%in%c("TCGA-31-1950-01A")]<-1
male.mat$`Loss of Xa`[male.mat$sample%in%c("TCGA-BJ-A28W-01A")]<-0
male.mat$`Loss of Xi`[male.mat$sample%in%c("TCGA-BJ-A28W-01A")]<-1

male.mat$`Segmental Xi gain`[male.mat$`Gain of Xi`==1|
                               male.mat$`Arm-level Xi gain`==1]<-0
male.mat$`Arm-level Xi gain`[male.mat$`Gain of Xi`==1]<-0
male.mat$`Segmental Xi loss`[male.mat$`Loss of Xi`==1|
                               male.mat$`Arm-level Xi loss`==1]<-0
male.mat$`Arm-level Xi loss`[male.mat$`Loss of Xi`==1]<-0

male.mat$category<-"No loss or gain of X"
male.mat$category[male.mat$`Loss of Xi`==1]<-"Loss of Xi"
male.mat$category[male.mat$`Gain of Xi`==1]<-"Gain of Xi"
male.mat$category[male.mat$`Arm-level Xi gain`==1]<-"Arm-level Xi gain"
male.mat$category[male.mat$`Arm-level Xi loss`==1]<-"Arm-level Xi loss"
male.mat$category[male.mat$`Segmental Xi gain`==1]<-"Segmental Xi gain"
male.mat$category[male.mat$`Segmental Xi loss`==1]<-"Segmental Xi loss"
male.mat$category[male.mat$`Segmental Xi loss`==1&
                    male.mat$`Segmental Xi gain`==1]<-"Segmental Xi loss and Segmental Xi gain"
# male.mat$category[male.mat$`Homozygous deletion`==1]<-"Homozygous deletion"
# male.mat$category[male.mat$`Homozygous gain`]<-"Homozygous gain"
male.mat$number_of_doublings<-"No WGD"
male.mat$number_of_doublings[male.mat$ploidy>=2.5]<-"WGD"

sample.table.plot<-male.mat
sample.table.plot[,"ratio_count":=.N,by=c("category","number_of_doublings",
                                          "cohort")]
sample.table.plot[,"total_counts":=.N,by=c("number_of_doublings",
                                           "cohort")]
sample.table.plot$proportion<-sample.table.plot$ratio_count/sample.table.plot$total_counts

plot.dat<-sample.table.plot[!duplicated(
  sample.table.plot[,c("category","number_of_doublings","cohort")])]

plot.dat$group<-gsub(" and","\nand",plot.dat$category)
plot.dat$cohort<-gsub("_inocras","",plot.dat$cohort)

# plot.dat$cohort<-gsub("OV","Ovarian",plot.dat$cohort)
# plot.dat$cohort<-gsub("BRCA","Breast",plot.dat$cohort)
# plot.dat$cohort<-gsub("GBM","Glioblastoma",plot.dat$cohort)
# plot.dat$cohort<-gsub("UVM","Uveal melanoma",plot.dat$cohort)
# plot.dat$group<-factor(plot.dat$group,
#                        levels=c("4:0","3:1","2:2","2:1","2:0",
#                                 "1:2","1:0","1:1"))
# plot.dat$chromosome<-factor(plot.dat$chromosome,
#                             levels=c(seq(1,22),"X"))

plot.dat$group<-factor(plot.dat$group,levels=c("Segmental Xi gain",
                                               "Segmental Xi loss",
                                               "Segmental Xi loss\nand Segmental Xi gain",
                                               "Arm-level Xi gain",
                                               "Arm-level Xi loss",
                                               "Gain of Xi",
                                               "Loss of Xi",#"Homozygous deletion",
                                               #"Homozygous gain",
                                               "No loss or gain of X"))
# c25 <- c(
#   "dodgerblue2", "#E31A1C", # red
#   "green4",
#   "#6A3D9A", # purple
#   "#FF7F00", # orange
#   "deeppink1", "gold1",
#   "skyblue2", "#FB9A99", # lt pink
#   "palegreen2",
#   "#CAB2D6", # lt purple
#   "#FDBF6F", # lt orange
#   "gray70", "black","khaki2",
#   "maroon", "orchid1", "blue1", "steelblue4",
#   "darkturquoise", "green1", "yellow4", "yellow3",
#   "darkorange4", "brown","#1F77B4", "#9edae5","#8c564b","#17becf",
#   "#f7b6d2","#ff7f0e","#9467bd","#e377c2","#7f7f7f","#bcbd22"
# )

c25 <- c(
   "#E31A1C","dodgerblue2", # red
  "maroon",
  "#FF7F00",
  "#6A3D9A", # purple
  # orange
  "deeppink1","gold1",#"skyblue2","orchid2",
  "black"
)

ggplot(plot.dat, aes(fill=group, 
                     y=proportion, 
                     x=number_of_doublings)) + 
  geom_bar(position="stack", stat="identity") +
  facet_wrap(~cohort)+
  theme_classic()+
  scale_fill_manual("copy number alteration",
                    values=c25[1:length(unique(plot.dat$group))])+
  # scale_fill_manual("Xa:Xi ratio",
  #                   breaks = c("1:1","1:0","1:2",
  #                              "2:0","2:1","2:2","3:1","4:0"),
  #                   values = c("#1F77B4", "#FF7F0E","#8c564b","#17becf",
  #                              "#f7b6d2","#bcbd22","#7f7f7f","#9edae5"))+
  theme(axis.text.x=element_text(size=16,color="black",
                                 angle=75,hjust=1),
        axis.text.y=element_text(size=16,color="black"),
        axis.title=element_text(size=16,color="black"),
        legend.text=element_text(size=16),
        legend.title=element_text(size=16),
        strip.text=element_text(size=16),
        strip.background = element_blank())+
  ylab('Proportion of tumors')+
  xlab('Whole genome doubling status')
ggsave(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/CN_ratios_by_wgd_binary_Xi_Xa_all_cohorts_female_reploid_recolor_empirical_xi_review_OV_loss.pdf"),
       width=13,height=13)
ggsave(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/CN_ratios_by_wgd_binary_Xi_Xa_all_cohorts_female_reploid_recolor_empirical_xi_review_OV_loss.png"),
       width=13,height=13)

## shared cohorts
ggplot(plot.dat[!plot.dat$cohort%in%c("OV","UCS","UCEC","CESC")], aes(fill=group, 
                     y=proportion, 
                     x=number_of_doublings)) + 
  geom_bar(position="stack", stat="identity") +
  facet_wrap(~cohort)+
  theme_classic()+
  scale_fill_manual("copy number alteration",
                    values=c25[1:length(unique(plot.dat$group))])+
  # scale_fill_manual("Xa:Xi ratio",
  #                   breaks = c("1:1","1:0","1:2",
  #                              "2:0","2:1","2:2","3:1","4:0"),
  #                   values = c("#1F77B4", "#FF7F0E","#8c564b","#17becf",
  #                              "#f7b6d2","#bcbd22","#7f7f7f","#9edae5"))+
  theme(axis.text.x=element_text(size=16,color="black",
                                 angle=75,hjust=1),
        axis.text.y=element_text(size=16,color="black"),
        axis.title=element_text(size=16,color="black"),
        legend.text=element_text(size=16),
        legend.title=element_text(size=16),
        strip.text=element_text(size=16),
        strip.background = element_blank())+
  ylab('Proportion of tumors')+
  xlab('Whole genome doubling status')
ggsave(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/CN_ratios_by_wgd_binary_Xi_Xa_all_cohorts_female_reploid_recolor_empirical_xi_review_OV_loss_shared.pdf"),
       width=13,height=13)
ggsave(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/CN_ratios_by_wgd_binary_Xi_Xa_all_cohorts_female_reploid_recolor_empirical_xi_review_OV_loss_shared.png"),
       width=13,height=13)

ggplot(plot.dat[plot.dat$cohort%in%c("OV","UCS","UCEC","CESC")], aes(fill=group, 
                                                                      y=proportion, 
                                                                      x=number_of_doublings)) + 
  geom_bar(position="stack", stat="identity") +
  facet_wrap(~cohort)+
  theme_classic()+
  scale_fill_manual("copy number alteration",
                    values=c25[1:length(unique(plot.dat$group))])+
  # scale_fill_manual("Xa:Xi ratio",
  #                   breaks = c("1:1","1:0","1:2",
  #                              "2:0","2:1","2:2","3:1","4:0"),
  #                   values = c("#1F77B4", "#FF7F0E","#8c564b","#17becf",
  #                              "#f7b6d2","#bcbd22","#7f7f7f","#9edae5"))+
  theme(axis.text.x=element_text(size=16,color="black",
                                 angle=75,hjust=1),
        axis.text.y=element_text(size=16,color="black"),
        axis.title=element_text(size=16,color="black"),
        legend.text=element_text(size=16),
        legend.title=element_text(size=16),
        strip.text=element_text(size=16),
        strip.background = element_blank())+
  ylab('Proportion of tumors')+
  xlab('Whole genome doubling status')
ggsave(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/CN_ratios_by_wgd_binary_Xi_Xa_all_cohorts_female_reploid_recolor_empirical_xi_review_OV_loss_femaleonly.pdf"),
       width=13,height=13)
ggsave(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/CN_ratios_by_wgd_binary_Xi_Xa_all_cohorts_female_reploid_recolor_empirical_xi_review_OV_loss_femaleonly.png"),
       width=13,height=13)

## repeat but female only
participants<-dir("TCGA_terra_metadata/",pattern="participant.tsv")
participant.tables<-data.table()

for(i in 1:length(participants)){
  tmp.part<-fread(paste0("TCGA_terra_metadata/",participants[i]))
  participant.tables<-rbind(tmp.part,participant.tables,
                            fill=TRUE)
}
sample.table.plot<-assignment.table[
  !assignment.table$number_of_doublings%in%c("unclear","WGD")&
    (gsub("-01[A-Z]","",assignment.table$sample)%in%
       participant.tables$submitter_id[
         participant.tables$gender%in%c("female")]|
       assignment.table$cohort%in%c("OV_inocras","CESC","UCS","UCEC")),]

sample.table.xi<-sample.table.plot[grep(
  "Xi|No loss or gain of X|Homozygous gain|Homozygous deletion",sample.table.plot$group),
]
sample.table.xi$group[grep("gain of Xa and gain of Xi",
                           sample.table.xi$group)]<-"Gain of Xi"
sample.table.xi$group[grep("gain of Xa and loss of Xi",
                           sample.table.xi$group)]<-"Loss of Xi"
sample.table.xi$group[grepl("segmental gain of Xi",
                            sample.table.xi$group)&
                        !grepl(
                          "segmental loss of Xi and segmental gain of Xi",
                          sample.table.xi$group)]<-"Segmental gain of Xi"
sample.table.xi$group[grep("segmental loss of Xi",
                           sample.table.xi$group)]<-"Segmental loss of Xi"
sample.table.xi$group[grep("Arm-level gain of Xi",
                           sample.table.xi$group)]<-"Arm-level gain of Xi"
sample.table.xi$group[grep("Arm-level loss of Xi",
                           sample.table.xi$group)]<-"Arm-level loss of Xi"

sample.table.xa<-sample.table.plot[grep("Xa|No loss or gain of X|Homozygous",sample.table.plot$group),
]

sample.table.xa$group[grep("gain of Xa and gain of Xi",
                           sample.table.xa$group)]<-"Gain of Xa"
sample.table.xa$group[grep("gain of Xa and loss of Xi",
                           sample.table.xa$group)]<-"Gain of Xa"
sample.table.xa$group[grepl("segmental gain of Xa",
                            sample.table.xa$group)&
                        !grepl(
                          "segmental loss of Xa and segmental gain of Xa",
                          sample.table.xa$group)]<-"Segmental gain of Xa"
sample.table.xa$group[grep("segmental loss of Xa",
                           sample.table.xa$group)]<-"Segmental loss of Xa"
sample.table.xa$group[grep("Arm-level gain of Xa",
                           sample.table.xa$group)]<-"Arm-level gain of Xa"
sample.table.xa$group[grep("Arm-level loss of Xa",
                           sample.table.xa$group)]<-"Arm-level loss of Xa"

## first Xa, female
sample.table.plot<-sample.table.xa

sample.table.plot[,"ratio_count":=.N,by=c("group","number_of_doublings",
                                          "cohort")]
sample.table.plot[,"total_counts":=.N,by=c("number_of_doublings",
                                           "cohort")]
sample.table.plot$proportion<-sample.table.plot$ratio_count/sample.table.plot$total_counts

plot.dat<-sample.table.plot[!duplicated(
  sample.table.plot[,c("group","number_of_doublings","cohort")])]

plot.dat$group<-gsub(" and","\nand",plot.dat$group)
plot.dat$cohort<-gsub("_inocras","",plot.dat$cohort)
# plot.dat$cohort<-gsub("OV","Ovarian",plot.dat$cohort)
# plot.dat$cohort<-gsub("BRCA","Breast",plot.dat$cohort)
# plot.dat$cohort<-gsub("GBM","Glioblastoma",plot.dat$cohort)
# plot.dat$cohort<-gsub("UVM","Uveal melanoma",plot.dat$cohort)
# plot.dat$group<-factor(plot.dat$group,
#                        levels=c("4:0","3:1","2:2","2:1","2:0",
#                                 "1:2","1:0","1:1"))
# plot.dat$chromosome<-factor(plot.dat$chromosome,
#                             levels=c(seq(1,22),"X"))

plot.dat$group<-factor(plot.dat$group,levels=c("Segmental gain of Xa",
                                               "Segmental loss of Xa",
                                               "Arm-level gain of Xa",
                                               "Gain of Xa",
                                               "Homozygous gain",
                                               "Homozygous deletion",
                                               "No loss or gain of X"))
# c25 <- c(
#   "dodgerblue2", "#E31A1C", # red
#   "green4",
#   "#6A3D9A", # purple
#   "#FF7F00", # orange
#   "deeppink1", "gold1",
#   "skyblue2", "#FB9A99", # lt pink
#   "palegreen2",
#   "#CAB2D6", # lt purple
#   "#FDBF6F", # lt orange
#   "gray70", "black","khaki2",
#   "maroon", "orchid1", "blue1", "steelblue4",
#   "darkturquoise", "green1", "yellow4", "yellow3",
#   "darkorange4", "brown","#1F77B4", "#9edae5","#8c564b","#17becf",
#   "#f7b6d2","#ff7f0e","#9467bd","#e377c2","#7f7f7f","#bcbd22"
# )

c25 <- c(
  "dodgerblue2", "#E31A1C", # red
  "#6A3D9A", # purple
  "#FF7F00", # orange
  "deeppink1","gold1","black"
)

ggplot(plot.dat, aes(fill=group, 
                     y=proportion, 
                     x=number_of_doublings)) + 
  geom_bar(position="stack", stat="identity") +
  facet_wrap(~cohort)+
  theme_classic()+
  scale_fill_manual("copy number alteration",
                    values=c25[1:length(unique(plot.dat$group))])+
  # scale_fill_manual("Xa:Xi ratio",
  #                   breaks = c("1:1","1:0","1:2",
  #                              "2:0","2:1","2:2","3:1","4:0"),
  #                   values = c("#1F77B4", "#FF7F0E","#8c564b","#17becf",
  #                              "#f7b6d2","#bcbd22","#7f7f7f","#9edae5"))+
  theme(axis.text.x=element_text(size=16,color="black",
                                 angle=75,hjust=1),
        axis.text.y=element_text(size=16,color="black"),
        axis.title=element_text(size=16,color="black"),
        legend.text=element_text(size=16),
        legend.title=element_text(size=16),
        strip.text=element_text(size=16),
        strip.background = element_blank())+
  ylab('Proportion of tumors')+
  xlab('Whole genome doubling status')
ggsave(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/CN_ratios_by_wgd_binary_Xi_Xa_all_cohorts_female_reploid_recolor_female_only_nowgd_Xaonly_review.pdf"),
       width=13,height=13)
ggsave(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/CN_ratios_by_wgd_binary_Xi_Xa_all_cohorts_female_reploid_recolor_female_only_nowgd_Xaonly_review.png"),
       width=13,height=13)

## then Xi, female
sample.table.plot<-sample.table.xi

sample.table.plot[,"ratio_count":=.N,by=c("group","number_of_doublings",
                                          "cohort")]
sample.table.plot[,"total_counts":=.N,by=c("number_of_doublings",
                                           "cohort")]
sample.table.plot$proportion<-sample.table.plot$ratio_count/sample.table.plot$total_counts

plot.dat<-sample.table.plot[!duplicated(
  sample.table.plot[,c("group","number_of_doublings","cohort")])]

plot.dat$group<-gsub(" and","\nand",plot.dat$group)
plot.dat$cohort<-gsub("_inocras","",plot.dat$cohort)
# plot.dat$cohort<-gsub("OV","Ovarian",plot.dat$cohort)
# plot.dat$cohort<-gsub("BRCA","Breast",plot.dat$cohort)
# plot.dat$cohort<-gsub("GBM","Glioblastoma",plot.dat$cohort)
# plot.dat$cohort<-gsub("UVM","Uveal melanoma",plot.dat$cohort)
# plot.dat$group<-factor(plot.dat$group,
#                        levels=c("4:0","3:1","2:2","2:1","2:0",
#                                 "1:2","1:0","1:1"))
# plot.dat$chromosome<-factor(plot.dat$chromosome,
#                             levels=c(seq(1,22),"X"))

plot.dat$group<-factor(plot.dat$group,levels=c("Segmental gain of Xi",
                                               "Segmental loss of Xi",
                                               "Arm-level gain of Xi",
                                               "Arm-level loss of Xi",
                                               "Gain of Xi",
                                               "Loss of Xi",
                                               "Homozygous gain",
                                               "Homozygous deletion",
                                               "No loss or gain of X"))
# c25 <- c(
#   "dodgerblue2", "#E31A1C", # red
#   "green4",
#   "#6A3D9A", # purple
#   "#FF7F00", # orange
#   "deeppink1", "gold1",
#   "skyblue2", "#FB9A99", # lt pink
#   "palegreen2",
#   "#CAB2D6", # lt purple
#   "#FDBF6F", # lt orange
#   "gray70", "black","khaki2",
#   "maroon", "orchid1", "blue1", "steelblue4",
#   "darkturquoise", "green1", "yellow4", "yellow3",
#   "darkorange4", "brown","#1F77B4", "#9edae5","#8c564b","#17becf",
#   "#f7b6d2","#ff7f0e","#9467bd","#e377c2","#7f7f7f","#bcbd22"
# )

c25 <- c(
  "dodgerblue2", "#E31A1C", # red
  "#6A3D9A", # purple
  "palegreen2",
  "#FF7F00", # orange
  "skyblue2","deeppink1","gold1","black"
)

ggplot(plot.dat, aes(fill=group, 
                     y=proportion, 
                     x=number_of_doublings)) + 
  geom_bar(position="stack", stat="identity") +
  facet_wrap(~cohort)+
  theme_classic()+
  scale_fill_manual("copy number alteration",
                    values=c25[1:length(unique(plot.dat$group))])+
  # scale_fill_manual("Xa:Xi ratio",
  #                   breaks = c("1:1","1:0","1:2",
  #                              "2:0","2:1","2:2","3:1","4:0"),
  #                   values = c("#1F77B4", "#FF7F0E","#8c564b","#17becf",
  #                              "#f7b6d2","#bcbd22","#7f7f7f","#9edae5"))+
  theme(axis.text.x=element_text(size=16,color="black",
                                 angle=75,hjust=1),
        axis.text.y=element_text(size=16,color="black"),
        axis.title=element_text(size=16,color="black"),
        legend.text=element_text(size=16),
        legend.title=element_text(size=16),
        strip.text=element_text(size=16),
        strip.background = element_blank())+
  ylab('Proportion of tumors')+
  xlab('Whole genome doubling status')
ggsave(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/CN_ratios_by_wgd_binary_Xi_Xa_all_cohorts_female_reploid_recolor_female_only_nowgd_Xionly.pdf"),
       width=13,height=13)
ggsave(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/CN_ratios_by_wgd_binary_Xi_Xa_all_cohorts_female_reploid_recolor_female_only_nowgd_Xionly.png"),
       width=13,height=13)

## repeat but male only
# sample.table.plot<-assignment.table[
#   !assignment.table$number_of_doublings%in%c("unclear")]

sample.table.plot<-assignment.table[
  !assignment.table$number_of_doublings%in%c("unclear","WGD")&
    (gsub("-01[A-Z]","",assignment.table$sample)%in%
       participant.tables$submitter_id[
         participant.tables$gender%in%c("male")]|
       assignment.table$cohort%in%c("PRAD","TGCT")),]

sample.table.xa<-sample.table.plot[grep("Xa|No loss or gain of X|Homozygous",sample.table.plot$group),
]

sample.table.xa$group[grep("gain of Xa and gain of Xi",
                           sample.table.xa$group)]<-"Gain of Xa"
sample.table.xa$group[grep("gain of Xa and loss of Xi",
                           sample.table.xa$group)]<-"Gain of Xa"
sample.table.xa$group[grepl("segmental gain of Xa",
                            sample.table.xa$group)&
                        !grepl(
                          "segmental loss of Xa and segmental gain of Xa",
                          sample.table.xa$group)]<-"Segmental gain of Xa"
sample.table.xa$group[grep("segmental loss of Xa",
                           sample.table.xa$group)]<-"Segmental loss of Xa"
sample.table.xa$group[grep("Arm-level gain of Xa",
                           sample.table.xa$group)]<-"Arm-level gain of Xa"
sample.table.xa$group[grep("Arm-level loss of Xa",
                           sample.table.xa$group)]<-"Arm-level loss of Xa"

## first Xa, female
sample.table.plot<-sample.table.xa

sample.table.plot[,"ratio_count":=.N,by=c("group","number_of_doublings",
                                          "cohort")]
sample.table.plot[,"total_counts":=.N,by=c("number_of_doublings",
                                           "cohort")]
sample.table.plot$proportion<-sample.table.plot$ratio_count/sample.table.plot$total_counts

plot.dat<-sample.table.plot[!duplicated(
  sample.table.plot[,c("group","number_of_doublings","cohort")])]

plot.dat$group<-gsub(" and","\nand",plot.dat$group)
plot.dat$cohort<-gsub("_inocras","",plot.dat$cohort)
# plot.dat$cohort<-gsub("OV","Ovarian",plot.dat$cohort)
# plot.dat$cohort<-gsub("BRCA","Breast",plot.dat$cohort)
# plot.dat$cohort<-gsub("GBM","Glioblastoma",plot.dat$cohort)
# plot.dat$cohort<-gsub("UVM","Uveal melanoma",plot.dat$cohort)
# plot.dat$group<-factor(plot.dat$group,
#                        levels=c("4:0","3:1","2:2","2:1","2:0",
#                                 "1:2","1:0","1:1"))
# plot.dat$chromosome<-factor(plot.dat$chromosome,
#                             levels=c(seq(1,22),"X"))

plot.dat$group<-factor(plot.dat$group,levels=c("Segmental gain of Xa",
                                               "Segmental loss of Xa",
                                               "Arm-level gain of Xa",
                                               "Gain of Xa",
                                               "Loss of Xa",
                                               "No loss or gain of X"))
# c25 <- c(
#   "dodgerblue2", "#E31A1C", # red
#   "green4",
#   "#6A3D9A", # purple
#   "#FF7F00", # orange
#   "deeppink1", "gold1",
#   "skyblue2", "#FB9A99", # lt pink
#   "palegreen2",
#   "#CAB2D6", # lt purple
#   "#FDBF6F", # lt orange
#   "gray70", "black","khaki2",
#   "maroon", "orchid1", "blue1", "steelblue4",
#   "darkturquoise", "green1", "yellow4", "yellow3",
#   "darkorange4", "brown","#1F77B4", "#9edae5","#8c564b","#17becf",
#   "#f7b6d2","#ff7f0e","#9467bd","#e377c2","#7f7f7f","#bcbd22"
# )

c25 <- c(
  "dodgerblue2", "#E31A1C", # red
  "#6A3D9A", # purple
  "#FF7F00","skyblue","black"
)

ggplot(plot.dat, aes(fill=group, 
                     y=proportion, 
                     x=number_of_doublings)) + 
  geom_bar(position="stack", stat="identity") +
  facet_wrap(~cohort)+
  theme_classic()+
  scale_fill_manual("copy number alteration",
                    values=c25[1:length(unique(plot.dat$group))])+
  # scale_fill_manual("Xa:Xi ratio",
  #                   breaks = c("1:1","1:0","1:2",
  #                              "2:0","2:1","2:2","3:1","4:0"),
  #                   values = c("#1F77B4", "#FF7F0E","#8c564b","#17becf",
  #                              "#f7b6d2","#bcbd22","#7f7f7f","#9edae5"))+
  theme(axis.text.x=element_text(size=16,color="black",
                                 angle=75,hjust=1),
        axis.text.y=element_text(size=16,color="black"),
        axis.title=element_text(size=16,color="black"),
        legend.text=element_text(size=16),
        legend.title=element_text(size=16),
        strip.text=element_text(size=16),
        strip.background = element_blank())+
  ylab('Proportion of tumors')+
  xlab('Whole genome doubling status')
ggsave(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/CN_ratios_by_wgd_binary_Xi_Xa_all_cohorts_female_reploid_recolor_male_only_nowgd.pdf"),
       width=13,height=13)
ggsave(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/CN_ratios_by_wgd_binary_Xi_Xa_all_cohorts_female_reploid_recolor_male_only_nowgd.png"),
       width=13,height=13)

## plot proportion of deletion types by tumor type
sample.table.plot<-assignment.table[
  !assignment.table$number_of_doublings%in%c("unclear","WGD")]

sample.table.plot[,"total_counts":=.N,by=c("group",
                                           "cohort")]
sample.table.plot[,"group_sum":=sum(total_counts),by=c("group")]


plot.dat<-sample.table.plot[!duplicated(
  sample.table.plot[,c("group","cohort")])]

plot.dat$group<-gsub(" and","\nand",plot.dat$group)
plot.dat$cohort<-gsub("_inocras","",plot.dat$cohort)

ggplot(plot.dat[!plot.dat$group%in%c("No loss or gain of X")], aes(fill=cohort, 
                                                                   y=total_counts, 
                                                                   x=reorder(group,-total_counts,sum))) +
  geom_bar(position="stack", stat="identity") +
  theme_classic()+
  scale_fill_manual("copy number alteration",
                    values=c25[1:length(unique(plot.dat$group))])+
  # scale_fill_manual("Xa:Xi ratio",
  #                   breaks = c("1:1","1:0","1:2",
  #                              "2:0","2:1","2:2","3:1","4:0"),
  #                   values = c("#1F77B4", "#FF7F0E","#8c564b","#17becf",
  #                              "#f7b6d2","#bcbd22","#7f7f7f","#9edae5"))+
  theme(axis.text.x=element_text(size=16,color="black",
                                 angle=75,hjust=1),
        axis.text.y=element_text(size=16,color="black"),
        axis.title=element_text(size=16,color="black"),
        legend.text=element_text(size=16),
        legend.title=element_text(size=16),
        strip.text=element_text(size=16),
        strip.background = element_blank())+
  ylab('Number of cases')+
  xlab('Tumor type')
ggsave(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/cohort_by_scna_Xi_Xa_all_cohorts_female_reploid_withmale.pdf"),
       width=20,height=13)
ggsave(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/cohort_by_scna_Xi_Xa_all_cohorts_female_reploid_withmale.png"),
       width=20,height=13)

## split by wgd
c25 <- c(
  "dodgerblue2", "#E31A1C", # red
  "green4",
  "#6A3D9A", # purple
  "#FF7F00", # orange
  "deeppink1", "gold1",
  "skyblue2", "#FB9A99", # lt pink
  "palegreen2",
  "#CAB2D6", # lt purple
  "#FDBF6F", # lt orange
  "gray70", "khaki2",
  "maroon", "orchid1", "black", "blue1", "steelblue4",
  "darkturquoise", "green1", "yellow4", "yellow3",
  "darkorange4", "brown","#1F77B4", "#9edae5","#8c564b","#17becf",
  "#f7b6d2","#ff7f0e","#9467bd","#e377c2","#7f7f7f","#bcbd22"
)
sample.table.plot<-assignment.table[
  !assignment.table$number_of_doublings%in%c("unclear")]

sample.table.plot[,"total_counts":=.N,by=c("group","number_of_doublings",
                                           "cohort")]
sample.table.plot[,"total_sort_counts":=sum(total_counts),by=c("group","number_of_doublings")]
sample.table.plot[,"group_count":=.N,by=c("group",
                                          "cohort")]


plot.dat<-sample.table.plot[!duplicated(
  sample.table.plot[,c("group","cohort")])]

#plot.dat$group<-gsub(" and","\nand",plot.dat$group)
plot.dat$cohort<-gsub("_inocras","",plot.dat$cohort)
plot.dat[,"total_sort_counts":=sum(total_counts),by=c("group","number_of_doublings")]

ggplot(plot.dat[!plot.dat$group%in%c("No loss or gain of X")], aes(fill=cohort, 
                                                                   y=total_counts, 
                                                                   x=tidytext::reorder_within(group,-total_sort_counts,number_of_doublings))) +
  geom_bar(position="stack", stat="identity") +
  theme_classic()+
  scale_fill_manual("copy number alteration",
                    values=c25[1:length(unique(plot.dat$group))])+
  facet_wrap(~number_of_doublings,
             scales="free_x")+
  # scale_fill_manual("Xa:Xi ratio",
  #                   breaks = c("1:1","1:0","1:2",
  #                              "2:0","2:1","2:2","3:1","4:0"),
  #                   values = c("#1F77B4", "#FF7F0E","#8c564b","#17becf",
  #                              "#f7b6d2","#bcbd22","#7f7f7f","#9edae5"))+
  theme(axis.text.x=element_text(size=16,color="black",
                                 angle=75,hjust=1),
        axis.text.y=element_text(size=16,color="black"),
        axis.title=element_text(size=16,color="black"),
        legend.text=element_text(size=16),
        legend.title=element_text(size=16),
        strip.text=element_text(size=16),
        strip.background = element_blank())+
  ylab('Number of cases')+
  xlab('Tumor type')+
  scale_x_reordered()
ggsave(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/cohort_by_scna_wgd_Xi_Xa_all_cohorts_female_reploid_withmale.pdf"),
       width=20,height=13)
ggsave(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/cohort_by_scna_wgd_Xi_Xa_all_cohorts_female_reploid_withmale.png"),
       width=20,height=13)

## split by wgd, female only
## separate for Xa male, Xa female, Xi female 

sample.table.plot<-assignment.table[
  !assignment.table$number_of_doublings%in%c("unclear","WGD")&
    (gsub("-01[A-Z]","",assignment.table$sample)%in%
       participant.tables$submitter_id[
         participant.tables$gender%in%c("female")]|
       assignment.table$cohort%in%c("OV_inocras","CESC","UCS","UCEC")),]

sample.table.xi<-sample.table.plot[grep(
  "Xi|No loss or gain of X|Homozygous gain|Homozygous deletion",sample.table.plot$group),
]
sample.table.xi$group[grep("gain of Xa and gain of Xi",
                           sample.table.xi$group)]<-"Gain of Xi"
sample.table.xi$group[grep("gain of Xa and loss of Xi",
                           sample.table.xi$group)]<-"Loss of Xi"
sample.table.xi$group[grepl("segmental gain of Xi",
                            sample.table.xi$group)&
                        !grepl(
                          "segmental loss of Xi and segmental gain of Xi",
                          sample.table.xi$group)]<-"Segmental gain of Xi"
sample.table.xi$group[grep("segmental loss of Xi",
                           sample.table.xi$group)]<-"Segmental loss of Xi"
sample.table.xi$group[grep("Arm-level gain of Xi",
                           sample.table.xi$group)]<-"Arm-level gain of Xi"
sample.table.xi$group[grep("Arm-level loss of Xi",
                           sample.table.xi$group)]<-"Arm-level loss of Xi"

sample.table.xa<-sample.table.plot[grep("Xa|No loss or gain of X|Homozygous",sample.table.plot$group),
]

sample.table.xa$group[grep("gain of Xa and gain of Xi",
                           sample.table.xa$group)]<-"Gain of Xa"
sample.table.xa$group[grep("gain of Xa and loss of Xi",
                           sample.table.xa$group)]<-"Gain of Xa"
sample.table.xa$group[grepl("segmental gain of Xa",
                            sample.table.xa$group)&
                        !grepl(
                          "segmental loss of Xa and segmental gain of Xa",
                          sample.table.xa$group)]<-"Segmental gain of Xa"
sample.table.xa$group[grep("segmental loss of Xa",
                           sample.table.xa$group)]<-"Segmental loss of Xa"
sample.table.xa$group[grep("Arm-level gain of Xa",
                           sample.table.xa$group)]<-"Arm-level gain of Xa"
sample.table.xa$group[grep("Arm-level loss of Xa",
                           sample.table.xa$group)]<-"Arm-level loss of Xa"

sample.table.xa[,"total_counts":=.N,by=c("group","number_of_doublings",
                                         "cohort")]
sample.table.xa[,"total_sort_counts":=sum(total_counts),by=c("group","number_of_doublings")]
sample.table.xa[,"group_count":=.N,by=c("group",
                                        "cohort")]

sample.table.xi[,"total_counts":=.N,by=c("group","number_of_doublings",
                                         "cohort")]
sample.table.xi[,"total_sort_counts":=sum(total_counts),by=c("group","number_of_doublings")]
sample.table.xi[,"group_count":=.N,by=c("group",
                                        "cohort")]

## xa first, then xi
plot.dat<-sample.table.xa[!duplicated(
  sample.table.xa[,c("group","cohort")])]

#plot.dat$group<-gsub(" and","\nand",plot.dat$group)
plot.dat$cohort<-gsub("_inocras","",plot.dat$cohort)
plot.dat[,"total_sort_counts":=sum(total_counts),by=c("group","number_of_doublings")]

ggplot(plot.dat[!plot.dat$group%in%c("No loss or gain of X")
], aes(fill=cohort, 
       y=total_counts, 
       x=tidytext::reorder_within(group,-total_sort_counts,number_of_doublings))) +
  geom_bar(position="stack", stat="identity") +
  theme_classic()+
  scale_fill_manual("copy number alteration",
                    values=c25[1:length(unique(plot.dat$cohort))])+
  facet_wrap(~number_of_doublings,
             scales="free_x")+
  # scale_fill_manual("Xa:Xi ratio",
  #                   breaks = c("1:1","1:0","1:2",
  #                              "2:0","2:1","2:2","3:1","4:0"),
  #                   values = c("#1F77B4", "#FF7F0E","#8c564b","#17becf",
  #                              "#f7b6d2","#bcbd22","#7f7f7f","#9edae5"))+
  theme(axis.text.x=element_text(size=16,color="black",
                                 angle=75,hjust=1),
        axis.text.y=element_text(size=16,color="black"),
        axis.title=element_text(size=16,color="black"),
        legend.text=element_text(size=16),
        legend.title=element_text(size=16),
        strip.text=element_text(size=16),
        strip.background = element_blank())+
  ylab('Number of cases')+
  xlab('Tumor type')+
  scale_x_reordered()
ggsave(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/cohort_by_scna_wgd_Xi_Xa_all_cohorts_female_reploid_female_only_xa.pdf"),
       width=13,height=13)
ggsave(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/cohort_by_scna_wgd_Xi_Xa_all_cohorts_female_reploid_female_only_xa.png"),
       width=13,height=13)

plot.dat<-sample.table.xi[!duplicated(
  sample.table.xi[,c("group","cohort")])]

#plot.dat$group<-gsub(" and","\nand",plot.dat$group)
plot.dat$cohort<-gsub("_inocras","",plot.dat$cohort)
plot.dat[,"total_sort_counts":=sum(total_counts),by=c("group","number_of_doublings")]

ggplot(plot.dat[!plot.dat$group%in%c("No loss or gain of X")
], aes(fill=cohort, 
       y=total_counts, 
       x=tidytext::reorder_within(group,-total_sort_counts,number_of_doublings))) +
  geom_bar(position="stack", stat="identity") +
  theme_classic()+
  scale_fill_manual("copy number alteration",
                    values=c25[1:length(unique(plot.dat$cohort))])+
  facet_wrap(~number_of_doublings,
             scales="free_x")+
  # scale_fill_manual("Xa:Xi ratio",
  #                   breaks = c("1:1","1:0","1:2",
  #                              "2:0","2:1","2:2","3:1","4:0"),
  #                   values = c("#1F77B4", "#FF7F0E","#8c564b","#17becf",
  #                              "#f7b6d2","#bcbd22","#7f7f7f","#9edae5"))+
  theme(axis.text.x=element_text(size=16,color="black",
                                 angle=75,hjust=1),
        axis.text.y=element_text(size=16,color="black"),
        axis.title=element_text(size=16,color="black"),
        legend.text=element_text(size=16),
        legend.title=element_text(size=16),
        strip.text=element_text(size=16),
        strip.background = element_blank())+
  ylab('Number of cases')+
  xlab('Tumor type')+
  scale_x_reordered()
ggsave(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/cohort_by_scna_wgd_Xi_Xa_all_cohorts_female_reploid_female_only_xi.pdf"),
       width=13,height=13)
ggsave(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/cohort_by_scna_wgd_Xi_Xa_all_cohorts_female_reploid_female_only_xi.png"),
       width=13,height=13)

## split by wgd, male only
sample.table.plot<-assignment.table[
  !assignment.table$number_of_doublings%in%c("unclear","WGD")&
    (gsub("-01[A-Z]","",assignment.table$sample)%in%
       participant.tables$submitter_id[
         participant.tables$gender%in%c("male")]|
       assignment.table$cohort%in%c("PRAD","TGCT")),]

sample.table.xa<-sample.table.plot[grep("Xa|No loss or gain of X|Homozygous",sample.table.plot$group),
]

sample.table.xa$group[grep("gain of Xa and gain of Xi",
                           sample.table.xa$group)]<-"Gain of Xa"
sample.table.xa$group[grep("gain of Xa and loss of Xi",
                           sample.table.xa$group)]<-"Gain of Xa"
sample.table.xa$group[grepl("segmental gain of Xa",
                            sample.table.xa$group)&
                        !grepl(
                          "segmental loss of Xa and segmental gain of Xa",
                          sample.table.xa$group)]<-"Segmental gain of Xa"
sample.table.xa$group[grep("segmental loss of Xa",
                           sample.table.xa$group)]<-"Segmental loss of Xa"
sample.table.xa$group[grep("Arm-level gain of Xa",
                           sample.table.xa$group)]<-"Arm-level gain of Xa"
sample.table.xa$group[grep("Arm-level loss of Xa",
                           sample.table.xa$group)]<-"Arm-level loss of Xa"

sample.table.xa[,"total_counts":=.N,by=c("group","number_of_doublings",
                                         "cohort")]
sample.table.xa[,"total_sort_counts":=sum(total_counts),by=c("group","number_of_doublings")]
sample.table.xa[,"group_count":=.N,by=c("group",
                                        "cohort")]

plot.dat<-sample.table.xa[!duplicated(
  sample.table.xa[,c("group","cohort")])]

#plot.dat$group<-gsub(" and","\nand",plot.dat$group)
plot.dat$cohort<-gsub("_inocras","",plot.dat$cohort)
plot.dat[,"total_sort_counts":=sum(total_counts),by=c("group","number_of_doublings")]

ggplot(plot.dat[!plot.dat$group%in%c("No loss or gain of X")], aes(fill=cohort, 
                                                                   y=total_counts, 
                                                                   x=tidytext::reorder_within(group,-total_sort_counts,number_of_doublings))) +
  geom_bar(position="stack", stat="identity") +
  theme_classic()+
  scale_fill_manual("copy number alteration",
                    values=c25[1:length(unique(plot.dat$cohort))])+
  facet_wrap(~number_of_doublings,
             scales="free_x")+
  # scale_fill_manual("Xa:Xi ratio",
  #                   breaks = c("1:1","1:0","1:2",
  #                              "2:0","2:1","2:2","3:1","4:0"),
  #                   values = c("#1F77B4", "#FF7F0E","#8c564b","#17becf",
  #                              "#f7b6d2","#bcbd22","#7f7f7f","#9edae5"))+
  theme(axis.text.x=element_text(size=16,color="black",
                                 angle=75,hjust=1),
        axis.text.y=element_text(size=16,color="black"),
        axis.title=element_text(size=16,color="black"),
        legend.text=element_text(size=16),
        legend.title=element_text(size=16),
        strip.text=element_text(size=16),
        strip.background = element_blank())+
  ylab('Number of cases')+
  xlab('Tumor type')+
  scale_x_reordered()
ggsave(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/cohort_by_scna_wgd_Xi_Xa_all_cohorts_female_reploid_male_only_nowgd.pdf"),
       width=12,height=13)
ggsave(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/cohort_by_scna_wgd_Xi_Xa_all_cohorts_female_reploid_male_only_nowgd.png"),
       width=12,height=13)

plot.dt$cohort<-gsub("_inocras","",plot.dt$cohort)
# plot.dt$cohort<-gsub("OV","Ovarian",plot.dt$cohort)
# plot.dt$cohort<-gsub("BRCA","Breast",plot.dt$cohort)
# plot.dt$cohort<-gsub("GBM","Glioblastoma",plot.dt$cohort)
# plot.dt$cohort<-gsub("UVM","Uveal melanoma",plot.dt$cohort)
plot.dt$plot_mark<-gsub(",",",\n",plot.dt$mark_name)
ggplot(plot.dt,
       aes(y=breakpoint_proportion, x=mark_name,
           color=group)) + 
  geom_point(stat="identity",position=position_dodge(0.5))+
  #geom_boxplot(outlier.size=0,coef=0) +
  # stat_summary(fun.y = mean, fun.ymin = mean, fun.ymax = mean,
  #              geom = "point", width = 0.5)+
  scale_colour_manual("Whole genome doubling status",
                      values = c("#1f77b4","#ff7f0e"))+
  #stat_boxplot(geom="errorbar") + 
  facet_wrap(~cohort)+
  geom_errorbar(aes(ymin=lower_CI,ymax=upper_CI),
                stat="identity",position=position_dodge(0.5))+
  theme_classic()+
  theme(axis.text=element_text(size=14,color="black"),
        axis.text.x=element_text(size=14,color="black",
                                 angle=90,hjust=1,vjust=0.5),
        axis.title=element_text(size=14),
        legend.text = element_text(size=14), 
        legend.title = element_text(size=14),
        strip.text = element_text(size=14))+
  xlab("copy number alteration")+
  ylab(paste0("proportion of patients"))
ggsave(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/CN_ratios_by_wgd_binary_Xi_Xa_enrichments_allcohort_female_reploid.pdf"),
       width=20,height=15)
ggsave(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/CN_ratios_by_wgd_binary_Xi_Xa_enrichments_allcohort_female_reploid.png"),
       width=20,height=15)

## split by p53 status
mut.files<-dir("TCGA_phase/somatic_drivers",pattern=".maf")

stat.table<-data.table()
# search.strings<-c("loss of Xa|Loss of Xa|Homozygous deletion",
#                   "loss of Xi|Loss of Xi|Homozygous deletion",
#                   "gain of Xa|Gain of Xa",
#                   "gain of Xi|Gain of Xi",
#                   "gain of Xa and loss of Xi|gain of Xa and segmental gain of Xi|relative loss of Xi and gain of Xa",
#                   "Relative loss of Xa and gain of Xi",
#                   "segmental loss of Xa and segmental loss of Xi|Homozygous deletion",
#                   "gain of Xa and segmental gain of Xi|gain of Xa and gain of Xi")
# subgrp<-c("Loss of Xa","Loss of Xi","Gain of Xa","Gain of Xi",
#           "Gain of Xa, loss of Xi","Gain of Xi, loss of Xa",
#           "Loss of Xa, loss of Xi","Gain of Xi, gain of Xa")

plot.dt<-data.table()

for(i in 1:length(mut.files)){
  brca.maf<-fread(paste0("TCGA_phase/somatic_drivers/",
                         mut.files[i]))
  
  brca.p53.damage<-brca.maf[brca.maf$Hugo_Symbol%in%c("TP53")&
                              brca.maf$Variant_Classification%in%c("Splice_Site",
                                                                   "Nonsense_Mutation","Frame_Shift_Ins",
                                                                   "Frame_Shift_Del"),]
  chrt<-toupper(str_extract(mut.files[i],"[A-Za-z]+"))
  if(chrt%in%c("OV")){
    chrt<-"OV_inocras"
  }
  
  for(j in 1:length(search.strings)){
    
    tmp.table<-assignment.table[assignment.table$cohort%in%c(chrt)]
    wgd.trials<-tmp.table[tmp.table$sample%in%brca.p53.damage$Tumor_Sample_Barcode]
    wgd.hit<-wgd.trials[grep(search.strings[j],wgd.trials$group),]
    pop.hit<-tmp.table[grep(search.strings[j],tmp.table$group),]
    
    no.wgd.trials<-tmp.table[!tmp.table$sample%in%brca.p53.damage$Tumor_Sample_Barcode]
    no.wgd.hit<-no.wgd.trials[grep(search.strings[j],no.wgd.trials$group),]
    
    hyper.p.wgd<-hypergeom_test(nrow(wgd.hit),nrow(pop.hit),
                                nrow(tmp.table),nrow(wgd.trials))
    hyper.p.no.wgd<-hypergeom_test(nrow(no.wgd.hit),nrow(pop.hit),
                                   nrow(tmp.table),nrow(no.wgd.trials))
    
    tmp.stat.table<-data.table(cohort=rep(chrt,2),cn_phen=rep(subgrp[j],2),
                               p_val=c(hyper.p.wgd,hyper.p.no.wgd),
                               group=c("TP53 damaging mutation",
                                       "no TP53 damaging mutation"))
    
    stat.table<-rbind(tmp.stat.table,stat.table)
    
    temp.pop<-data.table(group=paste0("No damaging TP53 mutation"),
                         breakpoint_proportion=c(
                           nrow(pop.hit)/nrow(tmp.table)),
                         mark_name=subgrp[j],
                         cohort=chrt,
                         stringsAsFactors=F)
    
    if(nrow(tmp.table)>0){
      pop.ci<-binom.test(nrow(pop.hit),nrow(tmp.table),
                         nrow(pop.hit)/nrow(tmp.table))$conf.int
    }else{
      pop.ci<-c(1,1)
    }
    
    temp.pop$upper_CI<-pop.ci[2]
    temp.pop$lower_CI<-pop.ci[1]
    
    temp.panc<-data.table(group="Damaging TP53 mutation",
                          breakpoint_proportion=c(
                            nrow(wgd.hit)/nrow(wgd.trials)),
                          mark_name=subgrp[j],
                          cohort=chrt,
                          stringsAsFactors=F)
    
    if(nrow(wgd.trials)>0){
      pop.ci<-binom.test(nrow(wgd.hit),
                         nrow(wgd.trials),
                         nrow(wgd.hit)/nrow(wgd.trials))$conf.int
    }else{
      pop.ci<-c(1,1)
    }
    
    temp.panc$upper_CI<-c(pop.ci[2])
    temp.panc$lower_CI<-c(pop.ci[1])
    
    plot.dt<-rbind(temp.pop,temp.panc,plot.dt)
  }
}

stat.table$padj<-p.adjust(stat.table$p_val,method="fdr")

plot.dt$cohort<-gsub("_inocras","",plot.dt$cohort)
plot.dt$cohort<-gsub("OV","Ovarian",plot.dt$cohort)
plot.dt$cohort<-gsub("BRCA","Breast",plot.dt$cohort)
plot.dt$cohort<-gsub("GBM","Glioblastoma",plot.dt$cohort)
plot.dt$cohort<-gsub("UVM","Uveal melanoma",plot.dt$cohort)

plot.dt$group<-factor(plot.dt$group,levels=c("No damaging TP53 mutation",
                                             "Damaging TP53 mutation"))
ggplot(plot.dt[!plot.dt$cohort%in%c("Uveal melanoma")],
       aes(y=breakpoint_proportion, x=mark_name,
           color=group)) + 
  geom_point(stat="identity",position=position_dodge(0.5))+
  #geom_boxplot(outlier.size=0,coef=0) +
  # stat_summary(fun.y = mean, fun.ymin = mean, fun.ymax = mean,
  #              geom = "point", width = 0.5)+
  scale_colour_manual("TP53 mutation status",
                      values = c("#1f77b4","#ff7f0e"))+
  #stat_boxplot(geom="errorbar") + 
  facet_wrap(~cohort)+
  geom_errorbar(aes(ymin=lower_CI,ymax=upper_CI),
                stat="identity",position=position_dodge(0.5))+
  theme_classic()+
  theme(axis.text=element_text(size=14,color="black"),
        axis.text.x=element_text(size=14,color="black",
                                 angle=90,hjust=1,vjust=0.5),
        axis.title=element_text(size=14),
        legend.text = element_text(size=14), 
        legend.title = element_text(size=14),
        strip.text = element_text(size=14))+
  xlab("copy number alteration")+
  ylab(paste0("proportion of patients"))
ggsave(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/CN_ratios_by_tp53_Xi_Xa_enrichments_armseg_male.pdf"),
       width=13,height=13)
ggsave(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/CN_ratios_by_tp53_Xi_Xa_enrichments_armseg_male.png"),
       width=13,height=13)

## do enrichment of statuses relative to autosomal CN and breast cancer receptor status
## ESR1, PGR, HER2

## find enrichment for gains or deletions of Xa or Xi relative to autosomes
stat.table<-data.table()
plot.dt<-data.table()

length.scale<-c(1e6,5e6,10e6,50e6,100e6)

chr.arms<-fread("/czdata/References/GRCh38/ChrArms.txt")

chr.arms.right<-chr.arms[grep("q",chr.arms$label),]
chr.arms.right$chrom<-gsub("q|chr","",chr.arms.right$label)

for(chrt in unique(assignment.table$cohort)){
  for(len in length.scale){
    seg.assign<-fread(glue(
      "/czlab/mleventh/TCGA_phase/{chrt}/RNA_correct_phase/CN_Xi_Xa_annotated_segments.txt"))
    seg.assign$Chromosome<-gsub("chr","",seg.assign$Chromosome)
    
    seg.assign<-merge(seg.assign,chr.arms.right,by.x="Chromosome",
                      by.y="chrom")
    
    ov.pur.ploid<-fread(glue(
      "/czdata/mleventh/TCGA_terra_metadata/{chrt}_absolute.tsv"))
    
    # ov.pur.ploid$abs2_ploidy_WGS[
    #   ov.pur.ploid$abs_manual_review_status%in%c(
    #     "disagree with ABS2")]<-ov.pur.ploid$abs_manual_review_ploidy[
    #       ov.pur.ploid$abs_manual_review_status%in%c(
    #         "disagree with ABS2")]
    # ov.pur.ploid$abs2_purity_WGS[
    #   ov.pur.ploid$abs_manual_review_status%in%c(
    #     "disagree with ABS2")]<-ov.pur.ploid$abs_manual_review_purity[
    #       ov.pur.ploid$abs_manual_review_status%in%c(
    #         "disagree with ABS2")]
    
    seg.assign<-merge(seg.assign,ov.pur.ploid[,c("tumor_submitter_id",
                                                 "abs2_ploidy_WGS")],
                      by.x="sample_id",by.y="tumor_submitter_id")
    seg.assign$len_cut<-len
    
    total.segs<-seg.assign[seg.assign$length>pmin(len_cut,seg.assign$right),]
    del.pop<-total.segs[(total.segs$A_corr<0.5|total.segs$B_corr<0.5)|
                          (total.segs$A_corr<1.5&total.segs$abs2_ploidy_WGS>=3)|
                          (total.segs$B_corr<1.5&total.segs$abs2_ploidy_WGS>=3),]
    gain.pop<-total.segs[(total.segs$A_corr>1.5|total.segs$B_corr>1.5),]
    
    x.segs<-total.segs[total.segs$Chromosome%in%c("X"),]
    
    xa.gains<-x.segs[(x.segs$active_x%in%c("A")&x.segs$A_corr>1.5)|
                       (x.segs$active_x%in%c("B")&x.segs$B_corr>1.5)]
    xa.losses<-x.segs[(x.segs$active_x%in%c("A")&x.segs$A_corr<0.5)|
                        (x.segs$active_x%in%c("B")&x.segs$B_corr<0.5)|
                        (x.segs$active_x%in%c("A")&x.segs$A_corr<1.5&x.segs$abs2_ploidy_WGS>=3)|
                        (x.segs$active_x%in%c("B")&x.segs$B_corr<1.5&x.segs$abs2_ploidy_WGS>=3)]
    
    xi.gains<-x.segs[(x.segs$inactive_x%in%c("A")&x.segs$A_corr>1.5)|
                       (x.segs$inactive_x%in%c("B")&x.segs$B_corr>1.5)]
    xi.losses<-x.segs[(x.segs$inactive_x%in%c("A")&x.segs$A_corr<0.5)|
                        (x.segs$inactive_x%in%c("B")&x.segs$B_corr<0.5)|
                        (x.segs$inactive_x%in%c("A")&x.segs$A_corr<1.5&x.segs$abs2_ploidy_WGS>=3)|
                        (x.segs$inactive_x%in%c("B")&x.segs$B_corr<1.5&x.segs$abs2_ploidy_WGS>=3)]
    
    hyper.p.xa.gain<-hypergeom_test(nrow(xa.gains),nrow(gain.pop),
                                    nrow(total.segs),nrow(x.segs))
    hyper.p.xi.gain<-hypergeom_test(nrow(xi.gains),nrow(gain.pop),
                                    nrow(total.segs),nrow(x.segs))
    hyper.p.xa.loss<-hypergeom_test(nrow(xa.losses),nrow(del.pop),
                                    nrow(total.segs),nrow(x.segs))
    hyper.p.xi.loss<-hypergeom_test(nrow(xi.losses),nrow(del.pop),
                                    nrow(total.segs),nrow(x.segs))
    
    tmp.stat<-data.table(cohort=rep(chrt,4),p_val=c(hyper.p.xa.gain,hyper.p.xi.gain,
                                                    hyper.p.xa.loss,hyper.p.xi.loss),
                         statistic=c("Xa gain","Xi gain","Xa loss","Xi loss"),
                         size=len)
    stat.table<-rbind(tmp.stat,stat.table)
    
    temp.pop<-data.table(group=c("All gain","All gain","All loss","All loss"),
                         breakpoint_proportion=c(
                           nrow(gain.pop)/nrow(total.segs),
                           nrow(gain.pop)/nrow(total.segs),
                           nrow(del.pop)/nrow(total.segs),
                           nrow(del.pop)/nrow(total.segs)),
                         cohort=chrt,
                         size=len,
                         stringsAsFactors=F)
    
    
    pop.ci<-data.table(upper_CI=c(binom.test(nrow(gain.pop),nrow(total.segs),
                                             nrow(gain.pop)/nrow(total.segs))$conf.int[2],
                                  binom.test(nrow(gain.pop),nrow(total.segs),
                                             nrow(gain.pop)/nrow(total.segs))$conf.int[2],
                                  binom.test(nrow(del.pop),nrow(total.segs),
                                             nrow(del.pop)/nrow(total.segs))$conf.int[2],
                                  binom.test(nrow(del.pop),nrow(total.segs),
                                             nrow(del.pop)/nrow(total.segs))$conf.int[2]),
                       lower_CI=c(binom.test(nrow(gain.pop),nrow(total.segs),
                                             nrow(gain.pop)/nrow(total.segs))$conf.int[1],
                                  binom.test(nrow(gain.pop),nrow(total.segs),
                                             nrow(gain.pop)/nrow(total.segs))$conf.int[1],
                                  binom.test(nrow(del.pop),nrow(total.segs),
                                             nrow(del.pop)/nrow(total.segs))$conf.int[1],
                                  binom.test(nrow(del.pop),nrow(total.segs),
                                             nrow(del.pop)/nrow(total.segs))$conf.int[1]))
    
    temp.pop$upper_CI<-pop.ci$upper_CI
    temp.pop$lower_CI<-pop.ci$lower_CI
    
    temp.panc<-data.table(group=c("Xa gain","Xi gain","Xa loss","Xi loss"),
                          breakpoint_proportion=c(
                            nrow(xa.gains)/nrow(x.segs),
                            nrow(xi.gains)/nrow(x.segs),
                            nrow(xa.losses)/nrow(x.segs),
                            nrow(xi.losses)/nrow(x.segs)),
                          cohort=chrt,
                          size=len,
                          stringsAsFactors=F)
    
    
    pop.ci<-data.table(upper_CI=c(binom.test(nrow(xa.gains),nrow(x.segs),
                                             nrow(xa.gains)/nrow(x.segs))$conf.int[2],
                                  binom.test(nrow(xi.gains),nrow(x.segs),
                                             nrow(xi.gains)/nrow(x.segs))$conf.int[2],
                                  binom.test(nrow(xa.losses),nrow(x.segs),
                                             nrow(xa.losses)/nrow(x.segs))$conf.int[2],
                                  binom.test(nrow(xi.losses),nrow(x.segs),
                                             nrow(xi.losses)/nrow(x.segs))$conf.int[2]),
                       lower_CI=c(binom.test(nrow(xa.gains),nrow(x.segs),
                                             nrow(xa.gains)/nrow(x.segs))$conf.int[1],
                                  binom.test(nrow(xi.gains),nrow(x.segs),
                                             nrow(xi.gains)/nrow(x.segs))$conf.int[1],
                                  binom.test(nrow(xa.losses),nrow(x.segs),
                                             nrow(xa.losses)/nrow(x.segs))$conf.int[1],
                                  binom.test(nrow(xi.losses),nrow(x.segs),
                                             nrow(xi.losses)/nrow(x.segs))$conf.int[1]))
    
    temp.panc$upper_CI<-pop.ci$upper_CI
    temp.panc$lower_CI<-pop.ci$lower_CI
    
    plot.dt<-rbind(temp.pop,temp.panc,plot.dt)
  }
}
stat.table$padj<-p.adjust(stat.table$p_val,method="fdr")

plot.dt$cohort<-gsub("_inocras","",plot.dt$cohort)
plot.dt$cohort<-gsub("OV","Ovarian",plot.dt$cohort)
plot.dt$cohort<-gsub("BRCA","Breast",plot.dt$cohort)
plot.dt$cohort<-gsub("GBM","Glioblastoma",plot.dt$cohort)
plot.dt$cohort<-gsub("UVM","Uveal melanoma",plot.dt$cohort)

plot.dt$cn_size<-paste0(plot.dt$size/1e6,"MB")

plot.dt$cn_size<-factor(plot.dt$cn_size,levels=c("1MB","5MB","10MB",
                                                 "50MB","100MB"))

# plot.dt$group<-factor(plot.dt$group,levels=c("No damaging TP53 mutation",
#                                              "Damaging TP53 mutation"))
ggplot(plot.dt[grep("gain",plot.dt$group)],
       aes(y=breakpoint_proportion, x=cohort,
           color=group)) + 
  geom_point(stat="identity",position=position_dodge(0.5))+
  #geom_boxplot(outlier.size=0,coef=0) +
  # stat_summary(fun.y = mean, fun.ymin = mean, fun.ymax = mean,
  #              geom = "point", width = 0.5)+
  # scale_colour_manual("Copy number status",
  #                     values = c("#1f77b4","#7f7f7f","#ff7f0e","#8c564b",
  #                                "#bcbd22","#17becf"))+
  scale_colour_manual("Copy number status",
                      values = c("#1f77b4","#ff7f0e","#8c564b"))+
  #stat_boxplot(geom="errorbar") + 
  facet_wrap(~cn_size)+
  geom_errorbar(aes(ymin=lower_CI,ymax=upper_CI),
                stat="identity",position=position_dodge(0.5))+
  theme_classic()+
  theme(axis.text=element_text(size=14,color="black"),
        axis.text.x=element_text(size=14,color="black",
                                 angle=90,hjust=1,vjust=0.5),
        axis.title=element_text(size=14),
        legend.text = element_text(size=14), 
        legend.title = element_text(size=14),
        strip.text = element_text(size=14))+
  xlab("cohort")+
  ylab(paste0("proportion of patients"))
ggsave(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/gain_enrich_xi_xa.pdf"),
       width=13,height=9)
ggsave(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/gain_enrich_xi_xa.png"),
       width=13,height=9)

ggplot(plot.dt[grep("loss",plot.dt$group)],
       aes(y=breakpoint_proportion, x=cohort,
           color=group)) + 
  geom_point(stat="identity",position=position_dodge(0.5))+
  #geom_boxplot(outlier.size=0,coef=0) +
  # stat_summary(fun.y = mean, fun.ymin = mean, fun.ymax = mean,
  #              geom = "point", width = 0.5)+
  # scale_colour_manual("Copy number status",
  #                     values = c("#1f77b4","#7f7f7f","#ff7f0e","#8c564b",
  #                                "#bcbd22","#17becf"))+
  scale_colour_manual("Copy number status",
                      values = c("#1f77b4","#ff7f0e","#8c564b"))+
  #stat_boxplot(geom="errorbar") + 
  facet_wrap(~cn_size)+
  geom_errorbar(aes(ymin=lower_CI,ymax=upper_CI),
                stat="identity",position=position_dodge(0.5))+
  theme_classic()+
  theme(axis.text=element_text(size=14,color="black"),
        axis.text.x=element_text(size=14,color="black",
                                 angle=90,hjust=1,vjust=0.5),
        axis.title=element_text(size=14),
        legend.text = element_text(size=14), 
        legend.title = element_text(size=14),
        strip.text = element_text(size=14))+
  xlab("cohort")+
  ylab(paste0("proportion of patients"))
ggsave(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/loss_enrich_xi_xa.pdf"),
       width=13,height=9)
ggsave(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/loss_enrich_xi_xa.png"),
       width=13,height=9)

## find enrichment for gains or deletions of Xa or Xi relative to autosomes
## choose only single allele with the most copy number gains
stat.table<-data.table()
plot.dt<-data.table()

length.scale<-c(1,1e6,5e6,10e6,50e6,100e6)

chr.arms<-fread("/czdata/References/GRCh38/ChrArms.txt")

chr.arms.right<-chr.arms[grep("q",chr.arms$label),]
chr.arms.right$chrom<-gsub("q|chr","",chr.arms.right$label)

debug<-TRUE
for(chrt in unique(assignment.table$cohort)){
  for(len in length.scale){
    
    if(chrt%in%c("UCEC","OV_inocras","UCS","CESC")){
      seg.assign<-fread(glue(
        "/czlab/mleventh/TCGA_phase/{chrt}/RNA_correct_phase/CN_Xi_Xa_annotated_segments.txt"))
    }else{
      seg.assign<-fread(glue(
        "/czlab/mleventh/TCGA_phase/{chrt}/RNA_correct_phase/CN_Xi_Xa_annotated_segments_withmale.txt"))
    }
    if(debug){
      seg.assign[,"n_unique_chrom":=length(unique(Chromosome)),by="sample_id"]
      
      seg.assign.mistake<-seg.assign[seg.assign$n_unique_chrom==1,]
      
      segcompile<-fread(glue(
        "/czlab/mleventh/TCGA_phase/{chrt}/AS_CN_analyze/CN_annotated_segfiles.txt"))
      
      segcompile.fix<-segcompile[!segcompile$Chromosome%in%c("X")&
                                   segcompile$sample_id%in%seg.assign.mistake$sample_id]
      
      seg.assign<-rbind(seg.assign,segcompile.fix,fill=TRUE)
      
    }
    
    seg.assign$Chromosome<-gsub("chr","",seg.assign$Chromosome)
    
    seg.assign<-merge(seg.assign,chr.arms.right,by.x="Chromosome",
                      by.y="chrom")
    
    ov.pur.ploid<-fread(glue(
      "/czdata/mleventh/TCGA_terra_metadata/{chrt}_absolute.tsv"))
    ov.pur.ploid<-ov.pur.ploid[!duplicated(ov.pur.ploid$tumor_submitter_id)]
    
    # ov.pur.ploid$abs2_ploidy_WGS[
    #   ov.pur.ploid$abs_manual_review_status%in%c(
    #     "disagree with ABS2")]<-ov.pur.ploid$abs_manual_review_ploidy[
    #       ov.pur.ploid$abs_manual_review_status%in%c(
    #         "disagree with ABS2")]
    # ov.pur.ploid$abs2_purity_WGS[
    #   ov.pur.ploid$abs_manual_review_status%in%c(
    #     "disagree with ABS2")]<-ov.pur.ploid$abs_manual_review_purity[
    #       ov.pur.ploid$abs_manual_review_status%in%c(
    #         "disagree with ABS2")]
    
    seg.assign<-merge(seg.assign,ov.pur.ploid[,c("tumor_submitter_id",
                                                 "abs2_ploidy_WGS")],
                      by.x="sample_id",by.y="tumor_submitter_id")
    seg.assign$len_cut<-len
    
    seg.assign$ploidy_floor<-round(seg.assign$abs2_ploidy_WGS/2)
    seg.assign$ploidy_ceil<-round(seg.assign$abs2_ploidy_WGS/2)
    
    seg.assign$B_corr[is.na(seg.assign$B_corr)]<-round(
      seg.assign$abs2_ploidy_WGS[is.na(seg.assign$B_corr)]/2)
    
    seg.assign$ploidy_floor[!round(seg.assign$abs2_ploidy_WGS)%%2==0]<-floor(
      seg.assign$abs2_ploidy_WGS[!round(seg.assign$abs2_ploidy_WGS)%%2==0]/2)
    seg.assign$ploidy_ceil[!round(seg.assign$abs2_ploidy_WGS)%%2==0]<-ceiling(
      seg.assign$abs2_ploidy_WGS[!round(seg.assign$abs2_ploidy_WGS)%%2==0]/2)
    
    total.segs<-seg.assign[seg.assign$length>pmin(len_cut,seg.assign$right)&
                             seg.assign$length<seg.assign$left,]
    del.pop.a<-total.segs[(total.segs$A_corr<total.segs$ploidy_floor),]
    gain.pop.a<-total.segs[(total.segs$A_corr>total.segs$ploidy_ceil),]
    
    del.pop.b<-total.segs[(total.segs$B_corr<total.segs$ploidy_floor),]
    gain.pop.b<-total.segs[(total.segs$B_corr>total.segs$ploidy_ceil),]
    
    if(nrow(del.pop.a)>nrow(del.pop.b)){
      del.pop<-del.pop.a
    }else{
      del.pop<-del.pop.b
    }
    
    if(nrow(gain.pop.a)>nrow(gain.pop.b)){
      gain.pop<-gain.pop.a
    }else{
      gain.pop<-gain.pop.b
    }
    
    x.segs<-total.segs[total.segs$Chromosome%in%c("X"),]
    
    xa.gains<-x.segs[(x.segs$active_x%in%c("A")&x.segs$A_corr>x.segs$ploidy_ceil)|
                       (x.segs$active_x%in%c("B")&x.segs$B_corr>x.segs$ploidy_ceil)]
    xa.losses<-x.segs[(x.segs$active_x%in%c("A")&x.segs$A_corr<x.segs$ploidy_floor)|
                        (x.segs$active_x%in%c("B")&x.segs$B_corr<x.segs$ploidy_floor)]
    
    xi.gains<-x.segs[(x.segs$inactive_x%in%c("A")&x.segs$A_corr>x.segs$ploidy_ceil)|
                       (x.segs$inactive_x%in%c("B")&x.segs$B_corr>x.segs$ploidy_ceil)]
    xi.losses<-x.segs[(x.segs$inactive_x%in%c("A")&x.segs$A_corr<x.segs$ploidy_floor)|
                        (x.segs$inactive_x%in%c("B")&x.segs$B_corr<x.segs$ploidy_floor)]
    
    hyper.p.xa.gain<-hypergeom_test(nrow(xa.gains),nrow(gain.pop),
                                    nrow(total.segs),nrow(x.segs))
    hyper.p.xi.gain<-hypergeom_test(nrow(xi.gains),nrow(gain.pop),
                                    nrow(total.segs),nrow(x.segs))
    hyper.p.xa.loss<-hypergeom_test(nrow(xa.losses),nrow(del.pop),
                                    nrow(total.segs),nrow(x.segs))
    hyper.p.xi.loss<-hypergeom_test(nrow(xi.losses),nrow(del.pop),
                                    nrow(total.segs),nrow(x.segs))
    
    tmp.stat<-data.table(cohort=rep(chrt,4),p_val=c(hyper.p.xa.gain,hyper.p.xi.gain,
                                                    hyper.p.xa.loss,hyper.p.xi.loss),
                         statistic=c("Xa gain","Xi gain","Xa loss","Xi loss"),
                         size=len)
    stat.table<-rbind(tmp.stat,stat.table)
    
    temp.pop<-data.table(group=c("All gain","All gain","All loss","All loss"),
                         breakpoint_proportion=c(
                           nrow(gain.pop)/nrow(total.segs),
                           nrow(gain.pop)/nrow(total.segs),
                           nrow(del.pop)/nrow(total.segs),
                           nrow(del.pop)/nrow(total.segs)),
                         cohort=chrt,
                         size=len,
                         stringsAsFactors=F)
    
    
    pop.ci<-data.table(upper_CI=c(binom.test(nrow(gain.pop),nrow(total.segs),
                                             nrow(gain.pop)/nrow(total.segs))$conf.int[2],
                                  binom.test(nrow(gain.pop),nrow(total.segs),
                                             nrow(gain.pop)/nrow(total.segs))$conf.int[2],
                                  binom.test(nrow(del.pop),nrow(total.segs),
                                             nrow(del.pop)/nrow(total.segs))$conf.int[2],
                                  binom.test(nrow(del.pop),nrow(total.segs),
                                             nrow(del.pop)/nrow(total.segs))$conf.int[2]),
                       lower_CI=c(binom.test(nrow(gain.pop),nrow(total.segs),
                                             nrow(gain.pop)/nrow(total.segs))$conf.int[1],
                                  binom.test(nrow(gain.pop),nrow(total.segs),
                                             nrow(gain.pop)/nrow(total.segs))$conf.int[1],
                                  binom.test(nrow(del.pop),nrow(total.segs),
                                             nrow(del.pop)/nrow(total.segs))$conf.int[1],
                                  binom.test(nrow(del.pop),nrow(total.segs),
                                             nrow(del.pop)/nrow(total.segs))$conf.int[1]))
    
    temp.pop$upper_CI<-pop.ci$upper_CI
    temp.pop$lower_CI<-pop.ci$lower_CI
    
    temp.panc<-data.table(group=c("Xa gain","Xi gain","Xa loss","Xi loss"),
                          breakpoint_proportion=c(
                            nrow(xa.gains)/nrow(x.segs),
                            nrow(xi.gains)/nrow(x.segs),
                            nrow(xa.losses)/nrow(x.segs),
                            nrow(xi.losses)/nrow(x.segs)),
                          cohort=chrt,
                          size=len,
                          stringsAsFactors=F)
    
    if(nrow(x.segs)>0){
      pop.ci<-data.table(upper_CI=c(binom.test(nrow(xa.gains),nrow(x.segs),
                                               nrow(xa.gains)/nrow(x.segs))$conf.int[2],
                                    binom.test(nrow(xi.gains),nrow(x.segs),
                                               nrow(xi.gains)/nrow(x.segs))$conf.int[2],
                                    binom.test(nrow(xa.losses),nrow(x.segs),
                                               nrow(xa.losses)/nrow(x.segs))$conf.int[2],
                                    binom.test(nrow(xi.losses),nrow(x.segs),
                                               nrow(xi.losses)/nrow(x.segs))$conf.int[2]),
                         lower_CI=c(binom.test(nrow(xa.gains),nrow(x.segs),
                                               nrow(xa.gains)/nrow(x.segs))$conf.int[1],
                                    binom.test(nrow(xi.gains),nrow(x.segs),
                                               nrow(xi.gains)/nrow(x.segs))$conf.int[1],
                                    binom.test(nrow(xa.losses),nrow(x.segs),
                                               nrow(xa.losses)/nrow(x.segs))$conf.int[1],
                                    binom.test(nrow(xi.losses),nrow(x.segs),
                                               nrow(xi.losses)/nrow(x.segs))$conf.int[1]))
    }else{
      pop.ci<-data.table(upper_CI=rep(0,4),
                         lower_CI=rep(0,4))
    }
    temp.panc$upper_CI<-pop.ci$upper_CI
    temp.panc$lower_CI<-pop.ci$lower_CI
    
    plot.dt<-rbind(temp.pop,temp.panc,plot.dt)
  }
}
stat.table$padj<-p.adjust(stat.table$p_val,method="fdr")

plot.dt$cohort<-gsub("_inocras","",plot.dt$cohort)
# plot.dt$cohort<-gsub("OV","Ovarian",plot.dt$cohort)
# plot.dt$cohort<-gsub("BRCA","Breast",plot.dt$cohort)
# plot.dt$cohort<-gsub("GBM","Glioblastoma",plot.dt$cohort)
# plot.dt$cohort<-gsub("UVM","Uveal melanoma",plot.dt$cohort)

plot.dt$cn_size<-paste0(plot.dt$size/1e6,"MB")
plot.dt$cn_size[plot.dt$size==1]<-"any segment"

plot.dt$cn_size<-factor(plot.dt$cn_size,levels=c("any segment","1MB","5MB","10MB",
                                                 "50MB","100MB"))

# plot.dt$group<-factor(plot.dt$group,levels=c("No damaging TP53 mutation",
#                                              "Damaging TP53 mutation"))
ggplot(plot.dt[grepl("gain",plot.dt$group)&
                 plot.dt$size<=10e6],
       aes(y=breakpoint_proportion, x=cohort,
           color=group)) + 
  geom_point(stat="identity",position=position_dodge(0.5))+
  #geom_boxplot(outlier.size=0,coef=0) +
  # stat_summary(fun.y = mean, fun.ymin = mean, fun.ymax = mean,
  #              geom = "point", width = 0.5)+
  # scale_colour_manual("Copy number status",
  #                     values = c("#1f77b4","#7f7f7f","#ff7f0e","#8c564b",
  #                                "#bcbd22","#17becf"))+
  scale_colour_manual("Copy number status",
                      values = c("#1f77b4","#ff7f0e","#8c564b"))+
  #stat_boxplot(geom="errorbar") + 
  facet_wrap(~cn_size)+
  geom_errorbar(aes(ymin=lower_CI,ymax=upper_CI),
                stat="identity",position=position_dodge(0.5))+
  theme_classic()+
  theme(axis.text=element_text(size=14,color="black"),
        axis.text.x=element_text(size=14,color="black",
                                 angle=90,hjust=1,vjust=0.5),
        axis.title=element_text(size=14),
        legend.text = element_text(size=14), 
        legend.title = element_text(size=14),
        strip.text = element_text(size=14))+
  xlab("cohort")+
  ylab(paste0("proportion of patients"))
ggsave(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/gain_enrich_xi_xa_single_allele_allcohort_reploid_withmale.pdf"),
       width=13,height=9)
ggsave(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/gain_enrich_xi_xa_single_allele_allcohort_reploid_withmale.png"),
       width=13,height=9)

ggplot(plot.dt[grepl("loss",plot.dt$group)&
                 plot.dt$size<=10e6],
       aes(y=breakpoint_proportion, x=cohort,
           color=group)) + 
  geom_point(stat="identity",position=position_dodge(0.5))+
  #geom_boxplot(outlier.size=0,coef=0) +
  # stat_summary(fun.y = mean, fun.ymin = mean, fun.ymax = mean,
  #              geom = "point", width = 0.5)+
  # scale_colour_manual("Copy number status",
  #                     values = c("#1f77b4","#7f7f7f","#ff7f0e","#8c564b",
  #                                "#bcbd22","#17becf"))+
  scale_colour_manual("Copy number status",
                      values = c("#1f77b4","#ff7f0e","#8c564b"))+
  #stat_boxplot(geom="errorbar") + 
  facet_wrap(~cn_size)+
  geom_errorbar(aes(ymin=lower_CI,ymax=upper_CI),
                stat="identity",position=position_dodge(0.5))+
  theme_classic()+
  theme(axis.text=element_text(size=14,color="black"),
        axis.text.x=element_text(size=14,color="black",
                                 angle=90,hjust=1,vjust=0.5),
        axis.title=element_text(size=14),
        legend.text = element_text(size=14), 
        legend.title = element_text(size=14),
        strip.text = element_text(size=14))+
  xlab("cohort")+
  ylab(paste0("proportion of patients"))
ggsave(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/loss_enrich_single_allele_xi_xa_allcohort_reploid_withmale.pdf"),
       width=13,height=9)
ggsave(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/loss_enrich_single_allele_xi_xa_allcohort_reploid_withmale.png"),
       width=13,height=9)

## repeat enrichment analysis for WGD in BRCA patients that are not basal
assignment.table.old<-fread("/czlab/mleventh/TCGA_phase/X_chrom_deseq/X_count_table_BRCA_OV_GBM_UVM_corrected_witharm.txt")

individ<-fread("TCGA_terra_metadata/BRCA_participant.tsv")
assignment.table<-assignment.table.old[assignment.table.old$cohort%in%c("BRCA")&
                                         gsub("-01[A-Z]","",
                                              assignment.table.old$sample)%in%
                                         individ$submitter_id[
                                           individ$disease_type%in%c(
                                             "Ductal and Lobular Neoplasms")
                                         ],]

category.count<-assignment.table[,.N,by=c("group","cohort")]
assignment.table$number_of_doublings<-"unclear"
assignment.table$number_of_doublings[
  assignment.table$ploidy>=3]<-"WGD"
assignment.table$number_of_doublings[
  assignment.table$ploidy<=2.5]<-"No WGD"

## test if there is a significant enrichment for whole loss, gain of active or inactive
## X in WGD individuals or non-wgd individuals
stat.table<-data.table()
search.strings.total<-c("Loss of Xa|Relative loss of Xa|Relative loss of Xa and gain of Xi",
                        "Loss of Xi|Relative loss of Xi|gain of Xa and loss of Xi|Relative loss of Xi and gain of Xa",
                        "Gain of Xa|gain of Xa and gain of Xi",
                        "Gain of Xi|gain of Xa and gain of Xi",
                        "gain of Xa and loss of Xi|Relative loss of Xi and gain of Xa",
                        "Relative loss of Xa and gain of Xi",
                        #"segmental loss of Xa and segmental loss of Xi|Homozygous deletion",
                        "gain of Xa and gain of Xi")
subgrp.total<-c("Loss of Xa","Loss of Xi","Gain of Xa","Gain of Xi",
                "Gain of Xa, loss of Xi","Gain of Xi, loss of Xa",
                #"Loss of Xa, loss of Xi",
                "Gain of Xi, gain of Xa")

search.strings.arm<-c("Arm-level loss of Xa|Arm-level loss of Xa and segmental gain of Xi",
                      "Arm-level loss of Xi|Arm-level loss of Xi and segmental gain of Xa|Arm-level loss of Xi and arm-level gain of Xa",
                      "Arm-level gain of Xa|Arm-level gain of Xa and segmental loss of Xi|Arm-level loss of Xi and arm-level gain of Xa",
                      "Arm-level gain of Xi",
                      "Arm-level loss of Xi and arm-level gain of Xa")
subgrp.arm<-c("Arm-level loss of Xa","Arm-level loss of Xi",
              "Arm-level gain of Xa","Arm-level Gain of Xi",
              "Arm-level gain of Xa, Arm-level loss of Xi")

search.strings.segmental<-c("segmental loss of Xa",
                            "segmental loss of Xi",
                            "segmental gain of Xa",
                            "segmental gain of Xi",
                            "segmental gain of Xa and segmental loss of Xi",
                            "segmental loss of Xa and segmental gain of Xi",
                            "segmental loss of Xa and segmental loss of Xi",
                            "segmental gain of Xa and segmental gain of Xi")
subgrp.segmental<-c("Segmental loss of Xa","Segmental loss of Xi",
                    "Segmental gain of Xa","Segmental gain of Xi",
                    "Segmental gain of Xa, segmental loss of Xi",
                    "Segmental gain of Xi, segmental loss of Xa",
                    "Segmental loss of Xa, segmental loss of Xi",
                    "Segmental gain of Xi, segmental gain of Xa")

search.strings<-c(search.strings.total,search.strings.arm,
                  search.strings.segmental)
subgrp<-c(subgrp.total,subgrp.arm,subgrp.segmental)
plot.dt<-data.table()
for(chrt in unique(assignment.table$cohort)){
  for(i in 1:length(search.strings)){
    tmp.table<-assignment.table[assignment.table$cohort%in%c(chrt)]
    wgd.trials<-tmp.table[tmp.table$number_of_doublings%in%c("WGD")]
    wgd.hit<-wgd.trials[grep(search.strings[i],wgd.trials$group),]
    pop.hit<-tmp.table[grep(search.strings[i],tmp.table$group),]
    
    no.wgd.trials<-tmp.table[!tmp.table$number_of_doublings%in%c("WGD")]
    no.wgd.hit<-no.wgd.trials[grep(search.strings[i],no.wgd.trials$group),]
    
    hyper.p.wgd<-hypergeom_test(nrow(wgd.hit),nrow(pop.hit),
                                nrow(tmp.table),nrow(wgd.trials))
    hyper.p.no.wgd<-hypergeom_test(nrow(no.wgd.hit),nrow(pop.hit),
                                   nrow(tmp.table),nrow(no.wgd.trials))
    
    tmp.stat.table<-data.table(cohort=rep(chrt,2),cn_phen=rep(subgrp[i],2),
                               p_val=c(hyper.p.wgd,hyper.p.no.wgd),
                               group=c("WGD","no WGD"))
    
    stat.table<-rbind(tmp.stat.table,stat.table)
    
    temp.pop<-data.table(group=paste0("No whole genome duplication"),
                         breakpoint_proportion=c(
                           nrow(pop.hit)/nrow(tmp.table)),
                         mark_name=subgrp[i],
                         cohort=chrt,
                         stringsAsFactors=F)
    pop.ci<-binom.test(nrow(pop.hit),nrow(tmp.table),
                       nrow(pop.hit)/nrow(tmp.table))$conf.int
    
    temp.pop$upper_CI<-pop.ci[2]
    temp.pop$lower_CI<-pop.ci[1]
    
    # sample.ci<-samplingbook::Sprop(m=nrow(pop.hit),n=nrow(tmp.table),
    #                                N=nrow(tmp.table),level=0.95)
    # temp.pop$upper_CI<-sample.ci$ci$exact[2]
    # temp.pop$lower_CI<-sample.ci$ci$exact[1]
    
    temp.panc<-data.table(group="Whole genome duplication",
                          breakpoint_proportion=c(
                            nrow(wgd.hit)/nrow(wgd.trials)),
                          mark_name=subgrp[i],
                          cohort=chrt,
                          stringsAsFactors=F)
    
    pop.ci<-binom.test(nrow(wgd.hit),
                       nrow(wgd.trials),
                       nrow(wgd.hit)/nrow(wgd.trials))$conf.int
    
    # sample.ci<-samplingbook::Sprop(m=nrow(wgd.hit),n=nrow(wgd.trials),
    #                     N=nrow(tmp.table),level=0.95)
    
    temp.panc$upper_CI<-c(pop.ci[2])
    temp.panc$lower_CI<-c(pop.ci[1])
    
    # temp.panc$upper_CI<-c(sample.ci$ci$exact[2])
    # temp.panc$lower_CI<-c(sample.ci$ci$exact[1])
    
    plot.dt<-rbind(temp.pop,temp.panc,plot.dt)
  }
}

stat.table$padj<-p.adjust(stat.table$p_val,method="fdr")

sample.table.plot<-assignment.table[
  !assignment.table$number_of_doublings%in%c("unclear")]

sample.table.plot[,"ratio_count":=.N,by=c("group","number_of_doublings",
                                          "cohort")]
sample.table.plot[,"total_counts":=.N,by=c("number_of_doublings",
                                           "cohort")]
sample.table.plot$proportion<-sample.table.plot$ratio_count/sample.table.plot$total_counts

plot.dat<-sample.table.plot[!duplicated(
  sample.table.plot[,c("group","number_of_doublings","cohort")])]

plot.dat$group<-gsub(" and","\nand",plot.dat$group)
plot.dat$cohort<-gsub("_inocras","",plot.dat$cohort)
plot.dat$cohort<-gsub("OV","Ovarian",plot.dat$cohort)
plot.dat$cohort<-gsub("BRCA","Breast",plot.dat$cohort)
plot.dat$cohort<-gsub("GBM","Glioblastoma",plot.dat$cohort)
plot.dat$cohort<-gsub("UVM","Uveal melanoma",plot.dat$cohort)

plot.dt$cohort<-gsub("_inocras","",plot.dt$cohort)
plot.dt$cohort<-gsub("OV","Ovarian",plot.dt$cohort)
plot.dt$cohort<-gsub("BRCA","Breast",plot.dt$cohort)
plot.dt$cohort<-gsub("GBM","Glioblastoma",plot.dt$cohort)
plot.dt$cohort<-gsub("UVM","Uveal melanoma",plot.dt$cohort)
plot.dt$plot_mark<-gsub(",",",\n",plot.dt$mark_name)
ggplot(plot.dt,
       aes(y=breakpoint_proportion, x=mark_name,
           color=group)) + 
  geom_point(stat="identity",position=position_dodge(0.5))+
  #geom_boxplot(outlier.size=0,coef=0) +
  # stat_summary(fun.y = mean, fun.ymin = mean, fun.ymax = mean,
  #              geom = "point", width = 0.5)+
  scale_colour_manual("Whole genome doubling status",
                      values = c("#1f77b4","#ff7f0e"))+
  #stat_boxplot(geom="errorbar") + 
  facet_wrap(~cohort)+
  geom_errorbar(aes(ymin=lower_CI,ymax=upper_CI),
                stat="identity",position=position_dodge(0.5))+
  theme_classic()+
  theme(axis.text=element_text(size=14,color="black"),
        axis.text.x=element_text(size=14,color="black",
                                 angle=90,hjust=1,vjust=0.5),
        axis.title=element_text(size=14),
        legend.text = element_text(size=14), 
        legend.title = element_text(size=14),
        strip.text = element_text(size=14))+
  xlab("copy number alteration")+
  ylab(paste0("proportion of patients"))
ggsave(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/CN_ratios_by_wgd_binary_Xi_Xa_enrichments_armseg_subtype.pdf"),
       width=13,height=15)
ggsave(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/CN_ratios_by_wgd_binary_Xi_Xa_enrichments_armseg_subtype.png"),
       width=13,height=15)

## write reference table
seg.assign<-fread(glue(
  "/czlab/mleventh/TCGA_phase/{cohort}/RNA_correct_phase/CN_Xi_Xa_annotated_segments.txt"))

sub.table<-seg.assign[!duplicated(seg.assign[,
                                             c("sample_id","active_x","inactive_x"),
                                             with=FALSE]),c("sample_id","active_x",
                                                            "inactive_x")]
write.table(sub.table,glue(
  "/czlab/mleventh/TCGA_phase/{cohort}/RNA_correct_phase/Xi_Xa_annotation_table.txt"),
  sep='\t',quote=F,row.names=F)


