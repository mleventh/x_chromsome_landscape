library(data.table)
library(ggplot2)
library(glue)
library(optparse)
library(ggVennDiagram)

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

chr.arms<-fread("/czdata/References/GRCh38/ChrArms.txt")
x.bound<-chr.arms$right[chr.arms$label%in%c("chrXp")]

cohort.list<-c("ACC",
  "BLCA","LGG","BRCA","CESC","CHOL","CRC","ESCA","GBM",
  "HNSC","KICH","KIRC","KIRP","LIHC","LUAD","LUSC","DLBC","MESO",
  "OV","PAAD","PCPG","SARC","SKCM","PRAD",
  "STAD","TGCT","THYM","THCA","UCS","UCEC","UVM")


classified.dt<-fread("X_chrom_deseq/TCGA_breakpoints/TCGA_CN_verified_breakpoints_chromothripsis_classify_stricter_bp_strandinfo.txt")

merge.table.cnbp<-merge(as.data.frame(table(classified.dt$cohort)),
                        as.data.frame(table(classified.dt$cohort[!grepl("No",
                         classified.dt$complex_category)])),by=c("Var1"))
merge.table.cnbp$perc<-merge.table.cnbp$Freq.y/merge.table.cnbp$Freq.x
merge.table.cnbp[order(merge.table.cnbp$perc,decreasing=TRUE),]

merge.table.cn<-merge(as.data.frame(table(classified.dt$cohort)),
                        as.data.frame(table(classified.dt$cohort[!grepl("No",
                                                                        classified.dt$complex_category)&
                                                                   !classified.dt$complex_category%in%
                                                                   c("Complex alterations on Xa or Xi")])),by=c("Var1"))
merge.table.cn$perc<-merge.table.cn$Freq.y/merge.table.cn$Freq.x
merge.table.cn[order(merge.table.cn$perc,decreasing=TRUE),]

merge.table.bp<-merge(as.data.frame(table(classified.dt$cohort)),
                      as.data.frame(table(classified.dt$cohort[!grepl("No",
                                                                      classified.dt$complex_category)&
                                                                 classified.dt$complex_category%in%
                                                                 c("Complex alterations on Xa or Xi")])),by=c("Var1"))
merge.table.bp$perc<-merge.table.bp$Freq.y/merge.table.bp$Freq.x
merge.table.bp[order(merge.table.bp$perc,decreasing=TRUE),]

## split by male and female, remove Xi dels
participants<-dir("TCGA_terra_metadata/",pattern="participant.tsv")
participant.tables<-data.table()

for(i in 1:length(participants)){
  tmp.part<-fread(paste0("TCGA_terra_metadata/",participants[i]))
  participant.tables<-rbind(tmp.part,participant.tables,
                            fill=TRUE)
}
complex.dt<-fread("X_chrom_deseq/TCGA_breakpoints/TCGA_CN_verified_breakpoints_chromothripsis_classify_stricter_bp_strandinfo.txt")
complex.dt<-complex.dt[!duplicated(complex.dt$sample_id)]
complex.dt$complex_category<-complex.dt$chromothripsis_status

complex.dt$sex<-""
complex.dt$sex[gsub("-[0-9A-Z]+$","",complex.dt$sample_id)%in%
                 participant.tables$submitter_id[
                   participant.tables$gender%in%c("male")]]<-"male"
complex.dt$sex[gsub("-[0-9A-Z]+$","",complex.dt$sample_id)%in%
                 participant.tables$submitter_id[
                   participant.tables$gender%in%c("female")]]<-"female"
complex.dt$complex_category<-paste0(complex.dt$complex_category," in ",
                                    complex.dt$sex)
complex.dt$complex_category[complex.dt$complex_category%in%c(
  "No complex alterations on Xa or Xi in male")]<-"No complex alterations on Xa in male"
complex.dt$complex_category[complex.dt$complex_category%in%c(
  "Complex alterations on Xa or Xi in male")]<-"Complex alterations on Xa in male"

complex.dt[,"alteration_count":=.N,by=c("complex_category","cohort")]
complex.dt[,"cohort_size":=.N,by=c("cohort")]
complex.dt$proportion_category<-complex.dt$alteration_count/complex.dt$cohort_size

complex.plot<-complex.dt[!duplicated(
  complex.dt[,c("cohort","complex_category")])]
complex.plot$cohort<-gsub("_inocras","",complex.plot$cohort)
complex.plot$total_cat<-complex.plot$complex_category
complex.plot$total_cat[grep("No complex alterations",
                            complex.plot$complex_category)]<-"No complex alterations"

no.changes<-complex.plot[complex.plot$total_cat%in%c
                         ("No complex alterations")]
sort.count<-no.changes[,sum(proportion_category),by=c("total_cat","cohort")]
sort.order<-sort.count[order(-sort.count$V1)]

complex.plot$cohort_label<-factor(complex.plot$cohort,
                                  levels=sort.order$cohort)
complex.plot$complex_category<-factor(complex.plot$complex_category,
                                      levels=c("No complex alterations on Xa or Xi in female",
                                               "No complex alterations on Xa in male",
                                               "Complex alterations on Xa in female",
                                               "Complex alterations on Xa in male",
                                               "Complex alterations on Xa and Xi in female",
                                               "Complex alterations on Xa or Xi in female",
                                               "Complex alterations on Xi in female"))

c25 <- c(
  "darkgray",
  "lightgray",
  "dodgerblue2", 
  "#a6cee3",
  "#6A3D9A",
  "#ff7f0e",
  "#E31A1C"
  
)

ggplot(complex.plot, aes(fill=complex_category, 
                         y=proportion_category, 
                         x=cohort_label)) + 
  geom_bar(position="stack", stat="identity") +
  theme_classic()+
  scale_fill_manual("copy number alteration",
                    values=c25[1:length(unique(complex.plot$complex_category))])+
  theme(axis.text.x=element_text(size=6,color="black"#,
                                 #angle=75,hjust=1
  ),
  axis.text.y=element_text(size=6,color="black"),
  axis.title=element_text(size=6,color="black"),
  legend.text=element_text(size=6),
  legend.title=element_text(size=6),
  strip.text=element_text(size=6),
  strip.background = element_blank())+
  ylab('Proportion of tumors')+
  xlab('Cohort')+
  coord_flip()
ggsave("X_chrom_deseq/prop_complex_events_malefemale_review_withmet_bp_CN_rescue_withstrand_stricter_november.pdf",width=3.770833,
       height=2.677083)
ggsave("X_chrom_deseq/prop_complex_events_malefemale_review_withmet_bp_CN_rescue_withstrand_stricter_november.png",width=3.770833,
       height=2.677083)

## remove patients with Xi loss and phase the breakpoints with copy 
## number breakpoints where possible
cohort.list<-c("ACC","BLCA","LGG","BRCA","CESC","CHOL","CRC","ESCA","GBM",
               "HNSC","KICH","KIRC","KIRP","LIHC","LUAD","LUSC","DLBC","MESO",
               "OV","PAAD","PCPG","SARC","SKCM",
               "PRAD",
               "STAD","TGCT","THYM","THCA","UCS","UCEC","UVM")

arm.dist<-data.table()
ov.pur.ploid<-data.table()
for(cohort in cohort.list){
  
  ov.pur.ploid.tmp<-fread(glue("TCGA_terra_metadata/{cohort}.tsv"))
  ov.pur.ploid.tmp$cohort<-cohort
  if(c("abs2_manual_review_ploidy")%in%colnames(ov.pur.ploid.tmp)){
    ov.pur.ploid.tmp$abs2_ploidy_WGS<-as.numeric(ov.pur.ploid.tmp$abs2_manual_review_ploidy)
    ov.pur.ploid.tmp$abs2_purity_WGS<-as.numeric(ov.pur.ploid.tmp$abs2_manual_review_purity)
  }
  ov.pur.ploid.tmp<-ov.pur.ploid.tmp[!duplicated(ov.pur.ploid.tmp$tumor_submitter_id)]
  ov.pur.ploid<-rbind(ov.pur.ploid,ov.pur.ploid.tmp,fill=TRUE)
  
  
  if(file.exists(paste0(cohort,
                        "/AS_CN_analyze/median_CN_by_sample_chr_armfemale.txt"))){
    female.arm<-fread(paste0(cohort,
                             "/AS_CN_analyze/median_CN_by_sample_chr_armfemale.txt"))
    female.arm$cohort<-cohort
  }else{
    female.arm<-data.table()
  }
  
  if(file.exists(paste0(cohort,
                        "/AS_CN_analyze/median_CN_by_sample_chr_armmale.txt"))){
    male.arm<-fread(paste0(cohort,
                           "/AS_CN_analyze/median_CN_by_sample_chr_armmale.txt"))
    male.arm$cohort<-cohort
  }else{
    male.arm<-data.table()
  }
  
  arm.dist<-rbind(arm.dist,male.arm,female.arm)
}

arm.dist.nocent<-arm.dist[!arm.dist$chr_arm%in%c("13p","14p","15p",
                                                 "21p","22p","PAR1","PAR2"
),]

dat.mat.X<-tidyr::pivot_wider(arm.dist.nocent[
  arm.dist.nocent$haplotype%in%c("A")&
    grepl("X",arm.dist.nocent$chr_arm)],
  names_from = chr_arm, values_from = haplotype_mean)

combine.x<-dat.mat.X[,c("Xip","Xiq")]
x.bool.loss<-round(combine.x)==0
x.bool.dt<-as.data.table(x.bool.loss)
x.bool.dt$cohort<-dat.mat.X$cohort
x.bool.dt$sample_id<-dat.mat.X$sample_id
x.bool.dt$Xi<-x.bool.dt$Xip&x.bool.dt$Xiq

## test with Xi deletions and without
participants<-dir("TCGA_terra_metadata/",pattern="participant.tsv")
participant.tables<-data.table()

for(i in 1:length(participants)){
  tmp.part<-fread(paste0("TCGA_terra_metadata/",participants[i]))
  participant.tables<-rbind(tmp.part,participant.tables,
                            fill=TRUE)
}

complex.dt<-fread("X_chrom_deseq/TCGA_breakpoints/TCGA_CN_verified_breakpoints_chromothripsis_classify_stricter_bp_strandinfo.txt")
complex.dt<-complex.dt[!duplicated(complex.dt$sample_id)]
complex.dt$complex_category<-complex.dt$chromothripsis_status

complex.dt$sex<-""
complex.dt$sex[gsub("-[0-9A-Z]+$","",complex.dt$sample_id)%in%
                 participant.tables$submitter_id[
                   participant.tables$gender%in%c("male")]]<-"male"
complex.dt$sex[gsub("-[0-9A-Z]+$","",complex.dt$sample_id)%in%
                 participant.tables$submitter_id[
                   participant.tables$gender%in%c("female")]]<-"female"
complex.dt$complex_category<-paste0(complex.dt$complex_category," in ",
                                    complex.dt$sex)
complex.dt$complex_category[complex.dt$complex_category%in%c(
  "No complex alterations on Xa or Xi in male")]<-"No complex alterations on Xa in male"
complex.dt$complex_category[complex.dt$complex_category%in%c(
  "Complex alterations on Xa or Xi in male")]<-"Complex alterations on Xa in male"

complex.dt$complex_category[
  complex.dt$sample_id%in%x.bool.dt$sample_id[x.bool.dt$Xi]&
    complex.dt$complex_category%in%
    c("Complex alterations on Xa or Xi in female")]<-"Complex alterations on Xa in female"

complex.dt$complex_category[
  (complex.dt$sample_id%in%x.bool.dt$sample_id[x.bool.dt$Xip]&
     complex.dt$xp_unphased_count>=3&
     complex.dt$complex_category%in%
     c("Complex alterations on Xa or Xi in female",
       "No complex alterations on Xa or Xi in female"))|
    ((complex.dt$sample_id%in%x.bool.dt$sample_id[x.bool.dt$Xiq]&
        complex.dt$xq_unphased_count>=3&
        complex.dt$complex_category%in%
        c("Complex alterations on Xa or Xi in female",
          "No complex alterations on Xa or Xi in female")))]<-"Complex alterations on Xa in female"

## do it removing Xi deletions
complex.dt<-fread("X_chrom_deseq/TCGA_breakpoints/TCGA_CN_verified_breakpoints_chromothripsis_classify_stricter_bp_strandinfo.txt")
complex.dt<-complex.dt[!duplicated(complex.dt$sample_id)]
complex.dt$complex_category<-complex.dt$chromothripsis_status

complex.dt<-complex.dt[!complex.dt$sample_id%in%x.bool.dt$sample_id[x.bool.dt$Xi]]
complex.dt$sex<-""
complex.dt$sex[gsub("-[0-9A-Z]+$","",complex.dt$sample_id)%in%
                 participant.tables$submitter_id[
                   participant.tables$gender%in%c("male")]]<-"male"
complex.dt$sex[gsub("-[0-9A-Z]+$","",complex.dt$sample_id)%in%
                 participant.tables$submitter_id[
                   participant.tables$gender%in%c("female")]]<-"female"
complex.dt$complex_category<-paste0(complex.dt$complex_category," in ",
                                    complex.dt$sex)
complex.dt$complex_category[complex.dt$complex_category%in%c(
  "No complex alterations on Xa or Xi in male")]<-"No complex alterations on Xa in male"
complex.dt$complex_category[complex.dt$complex_category%in%c(
  "Complex alterations on Xa or Xi in male")]<-"Complex alterations on Xa in male"

complex.dt$complex_category[
  complex.dt$sample_id%in%x.bool.dt$sample_id[x.bool.dt$Xi]&
    complex.dt$complex_category%in%
    c("Complex alterations on Xa or Xi in female")]<-"Complex alterations on Xa in female"

complex.dt$complex_category[
  (complex.dt$sample_id%in%x.bool.dt$sample_id[x.bool.dt$Xip]&
     complex.dt$xp_unphased_count>=3&
     complex.dt$complex_category%in%
     c("Complex alterations on Xa or Xi in female",
       "No complex alterations on Xa or Xi in female"))|
    ((complex.dt$sample_id%in%x.bool.dt$sample_id[x.bool.dt$Xiq]&
        complex.dt$xq_unphased_count>=3&
        complex.dt$complex_category%in%
        c("Complex alterations on Xa or Xi in female",
          "No complex alterations on Xa or Xi in female")))]<-"Complex alterations on Xa in female"

complex.dt[,"alteration_count":=.N,by=c("complex_category","cohort")]
complex.dt[,"cohort_size":=.N,by=c("cohort")]
complex.dt$proportion_category<-complex.dt$alteration_count/complex.dt$cohort_size

complex.plot<-complex.dt[!duplicated(
  complex.dt[,c("cohort","complex_category")])]
complex.plot$cohort<-gsub("_inocras","",complex.plot$cohort)
complex.plot$total_cat<-complex.plot$complex_category
complex.plot$total_cat[grep("No complex alterations",
                            complex.plot$complex_category)]<-"No complex alterations"

no.changes<-complex.plot[complex.plot$total_cat%in%c
                         ("No complex alterations")]
sort.count<-no.changes[,sum(proportion_category),by=c("total_cat","cohort")]
sort.order<-sort.count[order(-sort.count$V1)]

complex.plot$cohort_label<-factor(complex.plot$cohort,
                                  levels=sort.order$cohort)
complex.plot$complex_category<-factor(complex.plot$complex_category,
                                      levels=c("No complex alterations on Xa or Xi in female",
                                               "No complex alterations on Xa in male",
                                               "Complex alterations on Xa in female",
                                               "Complex alterations on Xa in male",
                                               "Complex alterations on Xa and Xi in female",
                                               "Complex alterations on Xa or Xi in female",
                                               "Complex alterations on Xi in female"))

c25 <- c(
  "darkgray",
  "lightgray",
  "dodgerblue2", 
  "#a6cee3",
  "#6A3D9A",
  "#ff7f0e",
  "#E31A1C"
)

ggplot(complex.plot, aes(fill=complex_category, 
                         y=proportion_category, 
                         x=cohort_label)) + 
  geom_bar(position="stack", stat="identity") +
  theme_classic()+
  scale_fill_manual("copy number alteration",
                    values=c25[1:length(unique(complex.plot$complex_category))])+
  # scale_fill_manual("Xa:Xi ratio",
  #                   breaks = c("1:1","1:0","1:2",
  #                              "2:0","2:1","2:2","3:1","4:0"),
  #                   values = c("#1F77B4", "#FF7F0E","#8c564b","#17becf",
  #                              "#f7b6d2","#bcbd22","#7f7f7f","#9edae5"))+
  theme(axis.text.x=element_text(size=6,color="black"#,
                                 #angle=75,hjust=1
  ),
  axis.text.y=element_text(size=6,color="black"),
  axis.title=element_text(size=6,color="black"),
  legend.text=element_text(size=6),
  legend.title=element_text(size=6),
  strip.text=element_text(size=6),
  strip.background = element_blank())+
  ylab('Proportion of tumors')+
  xlab('Cohort')+
  coord_flip()
ggsave("/czlab/mleventh/TCGA_phase/X_chrom_deseq/prop_complex_events_malefemale_review_withmet_bp_CN_xi_del_rescue_withstrand_stricter_november.pdf",width=3.770833,
       height=2.677083)
ggsave("/czlab/mleventh/TCGA_phase/X_chrom_deseq/prop_complex_events_malefemale_review_withmet_bp_CN_xi_del_rescue_withstrand_stricter_november.png",width=3.770833,
       height=2.677083)

## filter out the TCGA bans
sample.table.list<-fread("CGC_ref/TCGA_WGS_sample_decisions.tsv")

filter.samples<-sample.table.list[sample.table.list$`Decision 1`%in%c("remove")]

complex.dt.filt<-complex.dt[!complex.dt$sample_id%in%filter.samples$tumor_sample_id,]
complex.dt.filt[,"alteration_count":=.N,by=c("complex_category","cohort")]
complex.dt.filt[,"cohort_size":=.N,by=c("cohort")]
complex.dt.filt$proportion_category<-complex.dt.filt$alteration_count/complex.dt.filt$cohort_size

complex.plot<-complex.dt.filt[!duplicated(
  complex.dt.filt[,c("cohort","complex_category")])]
complex.plot$cohort<-gsub("_inocras","",complex.plot$cohort)
complex.plot$total_cat<-complex.plot$complex_category
complex.plot$total_cat[grep("No complex alterations",
                            complex.plot$complex_category)]<-"No complex alterations"

no.changes<-complex.plot[complex.plot$total_cat%in%c
                         ("No complex alterations")]
sort.count<-no.changes[,sum(proportion_category),by=c("total_cat","cohort")]
sort.order<-sort.count[order(-sort.count$V1)]

complex.plot$cohort_label<-factor(complex.plot$cohort,
                                  levels=sort.order$cohort)
complex.plot$complex_category<-factor(complex.plot$complex_category,
                                      levels=c("No complex alterations on Xa or Xi in female",
                                               "No complex alterations on Xa in male",
                                               "Complex alterations on Xa in female",
                                               "Complex alterations on Xa in male",
                                               "Complex alterations on Xa and Xi in female",
                                               "Complex alterations on Xa or Xi in female",
                                               "Complex alterations on Xi in female"))

c25 <- c(
  "darkgray",
  "lightgray",
  "dodgerblue2", 
  "#a6cee3",
  "#6A3D9A",
  "#ff7f0e",
  "#E31A1C"
)

## supplementary figure 9g
ggplot(complex.plot, aes(fill=complex_category, 
                         y=proportion_category, 
                         x=cohort_label)) + 
  geom_bar(position="stack", stat="identity") +
  theme_classic()+
  scale_fill_manual("copy number alteration",
                    values=c25[1:length(unique(complex.plot$complex_category))])+
  # scale_fill_manual("Xa:Xi ratio",
  #                   breaks = c("1:1","1:0","1:2",
  #                              "2:0","2:1","2:2","3:1","4:0"),
  #                   values = c("#1F77B4", "#FF7F0E","#8c564b","#17becf",
  #                              "#f7b6d2","#bcbd22","#7f7f7f","#9edae5"))+
  theme(axis.text.x=element_text(size=6,color="black"#,
                                 #angle=75,hjust=1
  ),
  axis.text.y=element_text(size=6,color="black"),
  axis.title=element_text(size=6,color="black"),
  legend.text=element_text(size=6),
  legend.title=element_text(size=6),
  strip.text=element_text(size=6),
  strip.background = element_blank())+
  ylab('Proportion of tumors')+
  xlab('Cohort')+
  coord_flip()
ggsave("X_chrom_deseq/prop_complex_events_malefemale_review_withmet_bp_CN_xi_del_rescue_withstrand_stricter_november_filtered.pdf",width=3.770833,
       height=2.677083)
ggsave("X_chrom_deseq/prop_complex_events_malefemale_review_withmet_bp_CN_xi_del_rescue_withstrand_stricter_november_filtered.png",width=3.770833,
       height=2.677083)
