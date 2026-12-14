library(data.table)
library(ggplot2)
library(ggrepel)

sub.chroms<-c("Xp","Xq")

arm.xa<-data.table()
arm.xi<-data.table()

cohort.list<-c("ACC","BLCA","LGG","BRCA","CESC","CHOL","CRC","ESCA","GBM",
               "HNSC","KICH","KIRC","KIRP","LIHC","LUAD","LUSC","DLBC","MESO",
               "OV_inocras","PAAD","PCPG","SARC","SKCM",
               "STAD","TGCT","THYM","THCA","UCS","UCEC","UVM")
## plot p-values of arm-level gains and losses

for(i in 1:length(cohort.list)){
  if(file.exists(paste0("/czdata/mleventh/TCGA_phase/",
                        cohort.list[i],
                        "/gistic/gistic_outs/Xa/broad_significance_results.txt"))){
  arm.gains.xa<-fread(paste0("/czdata/mleventh/TCGA_phase/",
                             cohort.list[i],
                             "/gistic/gistic_outs/Xa/broad_significance_results.txt"))
  arm.gains.xa$cohort<-cohort.list[i]
  arm.gains.xi<-fread(paste0("/czdata/mleventh/TCGA_phase/",
                                 cohort.list[i],
                                 "/gistic/gistic_outs/Xi/broad_significance_results.txt"))
  arm.gains.xi$cohort<-cohort.list[i]
  
  arm.xa<-rbind(arm.xa,arm.gains.xa)
  
  arm.xi<-rbind(arm.xi,arm.gains.xi)
  }
}
# arm.gains.gbm.xa<-fread("/czdata/mleventh/TCGA_phase/GBM/gistic/gistic_outs/Xa/broad_significance_results.txt")
# arm.gains.gbm.xa$cohort<-"Glioblastoma"
# 
# arm.gains.gbm.xi<-fread("/czdata/mleventh/TCGA_phase/GBM/gistic/gistic_outs/Xi/broad_significance_results.txt")
# arm.gains.gbm.xi$cohort<-"Glioblastoma"
# 
# arm.gains.uvm.xa<-fread("/czdata/mleventh/TCGA_phase/UVM/gistic/gistic_outs/Xa/broad_significance_results.txt")
# arm.gains.uvm.xa$cohort<-"Uveal melanoma"
# 
# arm.gains.uvm.xi<-fread("/czdata/mleventh/TCGA_phase/UVM/gistic/gistic_outs/Xi/broad_significance_results.txt")
# arm.gains.uvm.xi$cohort<-"Uveal melanoma"
# 
# arm.gains.brca.xa<-fread("/czdata/mleventh/TCGA_phase/BRCA/gistic/gistic_outs/Xa/broad_significance_results.txt")
# arm.gains.brca.xa$cohort<-"Breast cancer"
# 
# arm.gains.brca.xi<-fread("/czdata/mleventh/TCGA_phase/BRCA/gistic/gistic_outs/Xi/broad_significance_results.txt")
# arm.gains.brca.xi$cohort<-"Breast cancer"
# 
# arm.gains.ov.xa<-fread("/czdata/mleventh/TCGA_phase/OV_inocras/gistic/gistic_outs/Xa/broad_significance_results.txt")
# arm.gains.ov.xa$cohort<-"Ovarian cancer"
# 
# arm.gains.ov.xi<-fread("/czdata/mleventh/TCGA_phase/OV_inocras/gistic/gistic_outs/Xi/broad_significance_results.txt")
# arm.gains.ov.xi$cohort<-"Ovarian cancer"

## fill in missing arms
missing.dat.xa<-data.table(chromosome="Xa",`Amp q-value`=1,
                           `Del q-value`=1,
                           Arm=c("Xq",#"Xq",
                                 "Xp"),
                           cohort=c("BLCA",#"CRC",
                                    "THCA"))
missing.dat.xi<-data.table(chromosome="Xi",`Amp q-value`=1,
                           `Del q-value`=1,
                           Arm=c("Xq",#"Xq",
                                 "Xp"),
                           cohort=c("BLCA",#"CRC",
                                    "THCA"))

arm.xa<-rbind(arm.xa,missing.dat.xa,fill=TRUE)
arm.xi<-rbind(arm.xi,missing.dat.xi,fill=TRUE)

plot.xa<-data.table(chromosome="Xa",
                    Xap_amp_q_value=arm.xa$`Amp q-value`[arm.xa$Arm%in%c("Xp")],
                    Xaq_amp_q_value=arm.xa$`Amp q-value`[arm.xa$Arm%in%c("Xq")],
                    Xap_del_q_value=arm.xa$`Del q-value`[arm.xa$Arm%in%c("Xp")],
                    Xaq_del_q_value=arm.xa$`Del q-value`[arm.xa$Arm%in%c("Xq")],
                    cohort=arm.xa$cohort[arm.xa$Arm%in%c("Xp")])
plot.xa$cohort[plot.xa$cohort%in%c("OV_inocras")]<-"OV"
plot.xi<-data.table(chromosome="Xi",
                    Xip_amp_q_value=arm.xi$`Amp q-value`[arm.xi$Arm%in%c("Xp")],
                    Xiq_amp_q_value=arm.xi$`Amp q-value`[arm.xi$Arm%in%c("Xq")],
                    Xip_del_q_value=arm.xi$`Del q-value`[arm.xi$Arm%in%c("Xp")],
                    Xiq_del_q_value=arm.xi$`Del q-value`[arm.xi$Arm%in%c("Xq")],
                    cohort=arm.xi$cohort[arm.xi$Arm%in%c("Xp")])
plot.xi$cohort[plot.xi$cohort%in%c("OV_inocras")]<-"OV"

plot.xa$Xaq_log_amp_q_value<-(-log10(plot.xa$Xaq_amp_q_value))
plot.xa$Xap_log_amp_q_value<-(-log10(plot.xa$Xap_amp_q_value))
plot.xa$Xap_log_amp_q_value[is.infinite(plot.xa$Xap_log_amp_q_value)]<-16
plot.xa$Xaq_log_amp_q_value[is.infinite(plot.xa$Xaq_log_amp_q_value)]<-16

ggplot(data=plot.xa, aes(y=Xaq_log_amp_q_value,
                             x=Xap_log_amp_q_value
                             #color=label
)) +
  geom_point(stat="identity")+ 
  geom_hline(aes(yintercept=1), colour="red", linetype="dashed")+
  geom_vline(aes(xintercept=1), colour="red", linetype="dashed")+
  theme_classic()+
  geom_text_repel(aes(label=cohort),
                  size=6)+
  theme(legend.position = "none")+
  theme(axis.text=element_text(size=16,color="black"),
        axis.title=element_text(size=18,color="black"))+
  xlab(paste0('GISTIC Xap amplification\nFDR-adjusted p-value (-log10)'))+
  ylab('GISTIC Xaq amplification\nFDR-adjusted p-value (-log10)')
ggsave(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/GISTIC_arm_level_pvalue_xa_amp_fix_all.pdf"),width=10,height=7)
ggsave(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/GISTIC_arm_level_pvalue_xa_amp_fix_all.png"),width=10,height=7)

ggplot(data=plot.xa, aes(y=-log10(Xaq_del_q_value),
                         x=-log10(Xap_del_q_value)
                         #color=label
)) +
  geom_point(stat="identity")+ 
  geom_hline(aes(yintercept=1), colour="red", linetype="dashed")+
  geom_vline(aes(xintercept=1), colour="red", linetype="dashed")+
  theme_classic()+
  geom_text_repel(aes(label=cohort),
                  size=6,max.overlaps=15)+
  theme(legend.position = "none")+
  theme(axis.text=element_text(size=16,color="black"),
        axis.title=element_text(size=18,color="black"))+
  xlab(paste0('GISTIC Xap deletion\nFDR-adjusted p-value (-log10)'))+
  ylab('GISTIC Xaq deletion\nFDR-adjusted p-value (-log10)')
ggsave(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/GISTIC_arm_level_pvalue_xa_del_fix_all.pdf"),width=10,height=7)
ggsave(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/GISTIC_arm_level_pvalue_xa_del_fix_all.png"),width=10,height=7)

ggplot(data=plot.xi, aes(y=-log10(Xiq_amp_q_value),
                         x=-log10(Xip_amp_q_value)
                         #color=label
)) +
  geom_point(stat="identity")+ 
  geom_hline(aes(yintercept=1), colour="red", linetype="dashed")+
  geom_vline(aes(xintercept=1), colour="red", linetype="dashed")+
  theme_classic()+
  geom_text_repel(aes(label=cohort),
                  size=6,max.overlaps=15)+
  theme(legend.position = "none")+
  theme(axis.text=element_text(size=16,color="black"),
        axis.title=element_text(size=18,color="black"))+
  xlab(paste0('GISTIC Xip amplification\nFDR-adjusted p-value (-log10)'))+
  ylab('GISTIC Xiq amplification\nFDR-adjusted p-value (-log10)')
ggsave(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/GISTIC_arm_level_pvalue_xi_amp_fix_allcohort.pdf"),width=10,height=7)
ggsave(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/GISTIC_arm_level_pvalue_xi_amp_fix_allcohort.png"),width=10,height=7)

plot.xi$Xip_log_del_q_value<-(-log10(plot.xi$Xiq_del_q_value))
plot.xi$Xiq_log_del_q_value<-(-log10(plot.xi$Xiq_del_q_value))
plot.xi$Xip_log_del_q_value[is.infinite(plot.xi$Xip_log_del_q_value)]<-16
plot.xi$Xiq_log_del_q_value[is.infinite(plot.xi$Xiq_log_del_q_value)]<-16
plot.xi$cohort[plot.xi$cohort%in%c("OV_inocras")]<-"OV"
                                  
ggplot(data=plot.xi, aes(y=Xiq_log_del_q_value,
                         x=Xip_log_del_q_value
                         #color=label
)) +
  geom_point(stat="identity")+ 
  geom_hline(aes(yintercept=1), colour="red", linetype="dashed")+
  geom_vline(aes(xintercept=1), colour="red", linetype="dashed")+
  theme_classic()+
  geom_text_repel(aes(label=cohort),
                  size=6,max.overlaps=15)+
  theme(legend.position = "none")+
  theme(axis.text=element_text(size=16,color="black"),
        axis.title=element_text(size=18,color="black"))+
  xlab(paste0('GISTIC Xip deletion\nFDR-adjusted p-value (-log10)'))+
  ylab('GISTIC Xiq deletion\nFDR-adjusted p-value (-log10)')
ggsave(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/GISTIC_arm_level_pvalue_xi_del_fix.pdf"),width=10,height=7)
ggsave(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/GISTIC_arm_level_pvalue_xi_del_fix.png"),width=10,height=7)

## inspect individual peaks? later, not for lab meeting