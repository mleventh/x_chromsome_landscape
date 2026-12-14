library(data.table)
library(ggplot2)
#library(lsa)

cosine <- function(a, b) {
  sum(a * b) / (sqrt(sum(a^2)) * sqrt(sum(b^2)))
}

cohort.list<-c("KICH")

t.context <- apply(CJ(c('A','C','G','T'),c('A','C','G','T'),'[','T','>',c('A','C','G'),']',c('A','C','G','T'),c('A','C','G','T')),
                   1,paste,collapse="")
c.context <- apply(CJ(c('A','C','G','T'),c('A','C','G','T'),'[','C','>',c('A','C','G'),']',c('A','C','G','T'),c('A','C','G','T')),
                   1,paste,collapse="")

t.tri.context <- apply(CJ(c('A','C','G','T'),'[','T','>',c('A','C','G'),']',c('A','C','G','T')),
                       1,paste,collapse="")
c.tri.context <- apply(CJ(c('A','C','G','T'),'[','C','>',c('A','C','G'),']',c('A','C','G','T')),
                       1,paste,collapse="")
dnp.contexts<-c('AC>CA', 'AC>CG', 'AC>CT', 'AC>GA', 'AC>GG', 'AC>GT', 'AC>TA', 'AC>TG', 'AC>TT', 'AT>CA',
                'AT>CC', 'AT>CG', 'AT>GA', 'AT>GC', 'AT>TA', 'CC>AA', 'CC>AG', 'CC>AT', 'CC>GA', 'CC>GG',
                'CC>GT', 'CC>TA', 'CC>TG', 'CC>TT', 'CG>AT', 'CG>GC', 'CG>GT', 'CG>TA', 'CG>TC', 'CG>TT',
                'CT>AA', 'CT>AC', 'CT>AG', 'CT>GA', 'CT>GC', 'CT>GG', 'CT>TA', 'CT>TC', 'CT>TG', 'GC>AA',
                'GC>AG', 'GC>AT', 'GC>CA', 'GC>CG', 'GC>TA', 'TA>AT', 'TA>CG', 'TA>CT', 'TA>GC', 'TA>GG',
                'TA>GT', 'TC>AA', 'TC>AG', 'TC>AT', 'TC>CA', 'TC>CG', 'TC>CT', 'TC>GA', 'TC>GG', 'TC>GT',
                'TG>AA', 'TG>AC', 'TG>AT', 'TG>CA', 'TG>CC', 'TG>CT', 'TG>GA', 'TG>GC', 'TG>GT', 'TT>AA',
                'TT>AC', 'TT>AG', 'TT>CA', 'TT>CC', 'TT>CG', 'TT>GA', 'TT>GC', 'TT>GG')
indel.contexts<-c('Cdel1', 'Cdel2', 'Cdel3', 'Cdel4', 'Cdel5', 'Cdel6+',
                  'Tdel1', 'Tdel2', 'Tdel3', 'Tdel4', 'Tdel5', 'Tdel6+',
                  'Cins0', 'Cins1', 'Cins2', 'Cins3', 'Cins4', 'Cins5+',
                  'Tins0', 'Tins1', 'Tins2', 'Tins3', 'Tins4', 'Tins5+',
                  '2del1', '2del2', '2del3', '2del4', '2del5', '2del6+',
                  '3del1', '3del2', '3del3', '3del4', '3del5', '3del6+',
                  '4del1', '4del2', '4del3', '4del4', '4del5', '4del6+',
                  '5+del1', '5+del2', '5+del3', '5+del4', '5+del5', '5+del6+',
                  '2ins0', '2ins1', '2ins2', '2ins3', '2ins4', '2ins5+',
                  '3ins0', '3ins1', '3ins2', '3ins3', '3ins4', '3ins5+',
                  '4ins0', '4ins1', '4ins2', '4ins3', '4ins4', '4ins5+',
                  '5+ins0', '5+ins1', '5+ins2', '5+ins3', '5+ins4', '5+ins5+',
                  '2delm1', '3delm1', '3delm2', '4delm1', '4delm2', '4delm3',
                  '5+delm1', '5+delm2', '5+delm3', '5+delm4', '5+delm5+')

all.contexts<-data.table(context=c(t.context,c.context,dnp.contexts,
                                   indel.contexts))

trin.contexts<-data.table(context=t.tri.context,c.tri.context)
#mut.burden8<-fread("/czlab/mleventh/TCGA_phase/snv_associations/8_chrom_mutation_burden_genome.txt")

arm.dist<-data.table()
for(cohort in cohort.list){
  
  if(file.exists(paste0("/czlab/mleventh/TCGA_phase/",cohort,
                        "/AS_CN_analyze/review/recover/median_CN_by_sample_chr_armfemale.txt"))){
    female.arm<-fread(paste0("/czlab/mleventh/TCGA_phase/",cohort,
                             "/AS_CN_analyze/review/recover/median_CN_by_sample_chr_armfemale.txt"))
    female.arm$cohort<-cohort
  }else{
    female.arm<-data.table()
  }
  
  if(file.exists(paste0("/czlab/mleventh/TCGA_phase/",cohort,
                        "/AS_CN_analyze/review/recover/median_CN_by_sample_chr_armmale.txt"))){
    male.arm<-fread(paste0("/czlab/mleventh/TCGA_phase/",cohort,
                           "/AS_CN_analyze/review/recover/median_CN_by_sample_chr_armmale.txt"))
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

dat.mat.X[dat.mat.X<0]<-0

participants<-dir("TCGA_terra_metadata/",pattern="participant.tsv")
participant.tables<-data.table()

for(i in 1:length(participants)){
  tmp.part<-fread(paste0("TCGA_terra_metadata/",participants[i]))
  participant.tables<-rbind(tmp.part,participant.tables,
                            fill=TRUE)
}

dat.mat.X$submitter_id<-gsub("-[0-9A-Z]+$","",dat.mat.X$sample_id)
dat.mat.X$sex<-"male"
dat.mat.X$sex[dat.mat.X$submitter_id%in%participant.tables$submitter_id[
  participant.tables$gender%in%c("female")]]<-"female"

x.disomy<-dat.mat.X[which((round(dat.mat.X$Xip)==1&round(dat.mat.X$Xiq)==1&
                       round(dat.mat.X$Xap)==1&round(dat.mat.X$Xaq)==1)),]

x.monosomy.male<-dat.mat.X[which(round(dat.mat.X$Xap)==1&round(dat.mat.X$Xaq)==1&
                             dat.mat.X$sex%in%c("male")),]

x.monosomy.female<-dat.mat.X[which((round(dat.mat.X$Xip)==0&round(dat.mat.X$Xiq)==0&
                       round(dat.mat.X$Xap)==1&round(dat.mat.X$Xaq)==1)&
                         dat.mat.X$sex%in%c("female")),]

n.rand<-1e4
set.seed(42)
rand.res<-data.table()
test.results<-data.table()
for(cohort in c(cohort.list)){
  print(cohort)
  
  disomy.samples<-fread(paste0("/czlab/mleventh/TCGA_phase/snv_associations/burdens/recover/composite/signatures/",
                               cohort,
                               "_disomy_samples_chr_nonoverlap.txt"))
  disomy.samples$dict<-paste0(disomy.samples$sample,";",disomy.samples$chromosome)
  
  monosomy.samples<-fread(paste0("/czlab/mleventh/TCGA_phase/snv_associations/burdens/recover/composite/signatures/",
                               cohort,
                               "_monosomy_samples_chr_nonoverlap.txt"))
  
  monosomy.samples$dict<-paste0(monosomy.samples$sample,";",monosomy.samples$chromosome)
  
  snvs<-fread(paste0("TCGA_mutation_sigs/sig-pcawg-intersect-20260730/",
                     cohort,"_annotated_maf.txt"))
  
  snvs$dict<-paste0(snvs$Tumor_Sample_Barcode,";",gsub("chr","",snvs$Chromosome))
  
  snvs.disomy<-snvs[snvs$dict%in%disomy.samples$dict,]
  
  snvs.monosomy<-snvs[snvs$dict%in%monosomy.samples$dict]
  
  snvs.x<-snvs[(snvs$Tumor_Sample_Barcode%in%x.disomy$sample_id&
                  snvs$Chromosome%in%c("chrX")),]
  
  snvs.xa.male<-snvs[(snvs$Tumor_Sample_Barcode%in%x.monosomy.male$sample_id&
                  snvs$Chromosome%in%c("chrX")),]
  
  snvs.xa.fem<-snvs[(snvs$Tumor_Sample_Barcode%in%x.monosomy.female$sample_id&
                        snvs$Chromosome%in%c("chrX")),]
  rm(snvs)
  
  intersec.sample<-intersect(snvs.disomy$Tumor_Sample_Barcode,
                             snvs.x$Tumor_Sample_Barcode)
  
  snvs.disomy$context_trin<-substring(snvs.disomy$context,2,8)
  snvs.monosomy$context_trin<-substring(snvs.monosomy$context,2,8)
  snvs.x$context_trin<-substring(snvs.x$context,2,8)
  snvs.xa.fem$context_trin<-substring(snvs.xa.fem$context,2,8)
  snvs.xa.male$context_trin<-substring(snvs.xa.male$context,2,8)
  
  context.count<-snvs.disomy[snvs.disomy$Tumor_Sample_Barcode%in%
                               intersec.sample&
                               snvs.disomy$Variant_Type%in%c("SNP"),
                             .N,by=c("context_trin")]
  context.count$perc<-context.count$N/sum(context.count$N)
  colnames(context.count)[1]<-"context"
  context.count$sub<-stringr::str_extract(context.count$context,"[A-Z]>[A-Z]")
  context.count$plot_context<-paste0(substring(context.count$context,1,1),
                                     substring(context.count$context,3,3),
                                     substring(context.count$context,7,7))
  
  context.count.x<-snvs.x[snvs.x$Tumor_Sample_Barcode%in%
                            intersec.sample&
                            snvs.x$Variant_Type%in%c("SNP"),
                          .N,by=c("context_trin")]
  context.count.x$perc<-context.count.x$N/sum(context.count.x$N)
  colnames(context.count.x)[1]<-"context"
  
  context.count.x$sub<-stringr::str_extract(context.count.x$context,"[A-Z]>[A-Z]")
  context.count.x$plot_context<-paste0(substring(context.count.x$context,1,1),
                                     substring(context.count.x$context,3,3),
                                     substring(context.count.x$context,7,7))
  
  context.colors<-c("#75fbfb","#ea3323","#ffff54","#922ee5","#75fb4d",
                    "#0000f1")
  
  context.count$sub_levels<-factor(context.count$sub,
                                   levels=c("C>A","C>G","C>T","T>A","T>C","T>G"))
  ggplot(context.count, aes(
    y=perc,
    x=plot_context,
    fill=sub_levels
  )) +
    # geom_violin(draw_quantiles = c(0.25, 0.5, 0.75),
    #    adjust=15,
    #   drop=FALSE
    # )+
    geom_bar(stat="identity")+
    scale_fill_manual("Substitution",values=context.colors)+
    #geom_point(position=position_jitter(width=0.025))+
    theme_classic()+
    facet_wrap(~sub_levels,ncol=6)+
    theme(#axis.text.x=element_text(size=6,color="black",
           #                        angle=90,vjust = 0.5,hjust = 1),
          axis.text.x=element_blank(),
          axis.ticks.x=element_blank(),
          axis.text.y=element_text(size=6,color="black"),
          axis.title=element_text(size=6,color="black"),
          legend.text=element_text(size=6),
          legend.title=element_text(size=6),
          strip.text=element_text(size=6),
          strip.background = element_blank(),
          legend.key.size = unit(0.2, "cm"), 
          panel.border = element_rect(color = "black", fill = NA, size = 0.5),
          panel.spacing.x = unit(0, "cm"),
          legend.box.spacing = unit(0, "pt"), 
          legend.margin = margin(0, 0, 0, 0) )+
    ylab('Percent of single base substitutions')+
    xlab('Mutational context')
  ##full size
  ggsave("/czlab/mleventh/TCGA_phase/snv_associations/plots/kich_auto_mut_spectrum.png",
         width=13.15625,height=2.689343)
  ggsave("/czlab/mleventh/TCGA_phase/snv_associations/plots/kich_auto_mut_spectrum.pdf",
         width=13.15625,height=2.689343)
  ## fig size
  ggsave("/czlab/mleventh/TCGA_phase/snv_associations/plots/kich_auto_mut_spectrum_nolabel.png",
         width=3.2071,height=1.15885)
  ggsave("/czlab/mleventh/TCGA_phase/snv_associations/plots/kich_auto_mut_spectrum_nolabel.pdf",
         width=3.2071,height=1.15885)
  
  context.count.x$sub_levels<-factor(context.count.x$sub,
                                   levels=c("C>A","C>G","C>T","T>A","T>C","T>G"))
  ggplot(context.count.x, aes(
    y=perc,
    x=plot_context,
    fill=sub_levels
  )) +
    # geom_violin(draw_quantiles = c(0.25, 0.5, 0.75),
    #    adjust=15,
    #   drop=FALSE
    # )+
    geom_bar(stat="identity")+
    scale_fill_manual("Substitution",values=context.colors)+
    #geom_point(position=position_jitter(width=0.025))+
    theme_classic()+
    facet_wrap(~sub_levels,ncol=6)+
    theme(#axis.text.x=element_text(size=6,color="black",
           #                        angle=90,vjust = 0.5,hjust = 1),
      axis.text.x=element_blank(),
      axis.ticks.x=element_blank(),    
      axis.text.y=element_text(size=6,color="black"),
          axis.title=element_text(size=6,color="black"),
          legend.text=element_text(size=6),
          legend.title=element_text(size=6),
          strip.text=element_text(size=6),
          strip.background = element_blank(),
          legend.key.size = unit(0.2, "cm"), 
          panel.border = element_rect(color = "black", fill = NA, size = 0.5),
          panel.spacing.x = unit(0, "cm"),
          legend.box.spacing = unit(0, "pt"), 
          legend.margin = margin(0, 0, 0, 0) )+
    ylab('Percent of single base substitutions')+
    xlab('Mutational context')
  ## full size
  ggsave("/czlab/mleventh/TCGA_phase/snv_associations/plots/kich_x_mut_spectrum.png",
         width=13.15625,height=2.689343)
  ggsave("/czlab/mleventh/TCGA_phase/snv_associations/plots/kich_x_mut_spectrum.pdf",
         width=13.15625,height=2.689343)
  ## no label
  ggsave("/czlab/mleventh/TCGA_phase/snv_associations/plots/kich_x_mut_spectrum_nolabel.png",
         width=3.2071,height=1.15885)
  ggsave("/czlab/mleventh/TCGA_phase/snv_associations/plots/kich_x_mut_spectrum_nolabel.pdf",
         width=3.2071,height=1.15885)
  
  merge.count<-merge(context.count,context.count.x,by=c("context"),all.x=TRUE)
  merge.count$N.y[is.na(merge.count$N.y)]<-0
  print(cosine(merge.count$N.x,merge.count$N.y))
  
  intersec.sample<-intersect(snvs.monosomy$Tumor_Sample_Barcode,
                             snvs.xa.fem$Tumor_Sample_Barcode)
  
  context.count<-snvs.monosomy[snvs.monosomy$Tumor_Sample_Barcode%in%
                               intersec.sample&
                                 snvs.monosomy$Variant_Type%in%c("SNP"),
                             .N,by=c("context_trin")]
  context.count$perc<-context.count$N/sum(context.count$N)
  colnames(context.count)[1]<-"context"
  context.count$sub<-stringr::str_extract(context.count$context,"[A-Z]>[A-Z]")
  context.count$plot_context<-paste0(substring(context.count$context,1,1),
                                     substring(context.count$context,3,3),
                                     substring(context.count$context,7,7))
  
  context.count.x<-snvs.xa.fem[snvs.xa.fem$Tumor_Sample_Barcode%in%
                            intersec.sample&
                              snvs.xa.fem$Variant_Type%in%c("SNP"),
                          .N,by=c("context_trin")]
  context.count.x$perc<-context.count.x$N/sum(context.count.x$N)
  colnames(context.count.x)[1]<-"context"
  
  context.count.x$sub<-stringr::str_extract(context.count.x$context,"[A-Z]>[A-Z]")
  context.count.x$plot_context<-paste0(substring(context.count.x$context,1,1),
                                       substring(context.count.x$context,3,3),
                                       substring(context.count.x$context,7,7))
  
  context.colors<-c("#75fbfb","#ea3323","#ffff54","#922ee5","#75fb4d",
                    "#0000f1")
  
  context.count$sub_levels<-factor(context.count$sub,
                                   levels=c("C>A","C>G","C>T","T>A","T>C","T>G"))
  
  context.count.x$sub_levels<-factor(context.count.x$sub,
                                     levels=c("C>A","C>G","C>T","T>A","T>C","T>G"))
  
  ggplot(context.count, aes(
    y=perc,
    x=plot_context,
    fill=sub_levels
  )) +
    # geom_violin(draw_quantiles = c(0.25, 0.5, 0.75),
    #    adjust=15,
    #   drop=FALSE
    # )+
    geom_bar(stat="identity")+
    scale_fill_manual("Substitution",values=context.colors)+
    #geom_point(position=position_jitter(width=0.025))+
    theme_classic()+
    facet_wrap(~sub_levels,ncol=6)+
    theme(#axis.text.x=element_text(size=6,color="black",
           #                        angle=90,vjust = 0.5,hjust = 1),
          axis.text.x=element_blank(),
          axis.ticks.x=element_blank(),
          axis.text.y=element_text(size=6,color="black"),
          axis.title=element_text(size=6,color="black"),
          legend.text=element_text(size=6),
          legend.title=element_text(size=6),
          strip.text=element_text(size=6),
          strip.background = element_blank(),
          legend.key.size = unit(0.2, "cm"), 
          panel.border = element_rect(color = "black", fill = NA, size = 0.5),
          panel.spacing.x = unit(0, "cm"),
          legend.box.spacing = unit(0, "pt"), 
          legend.margin = margin(0, 0, 0, 0) )+
    ylab('Percent of single base substitutions')+
    xlab('Mutational context')
  ##full size
  ggsave("/czlab/mleventh/TCGA_phase/snv_associations/plots/kich_auto_mut_spectrum_female.png",
         width=13.15625,height=2.689343)
  ggsave("/czlab/mleventh/TCGA_phase/snv_associations/plots/kich_auto_mut_spectrum_female.pdf",
         width=13.15625,height=2.689343)
  ## fig size
  ggsave("/czlab/mleventh/TCGA_phase/snv_associations/plots/kich_auto_mut_spectrum_nolabel_female.png",
         width=3.10425,height=1.15885)
  ggsave("/czlab/mleventh/TCGA_phase/snv_associations/plots/kich_auto_mut_spectrum_nolabel_female.pdf",
         width=3.10425,height=1.15885)
  
  ggplot(context.count.x, aes(
    y=perc,
    x=plot_context,
    fill=sub_levels
  )) +
    # geom_violin(draw_quantiles = c(0.25, 0.5, 0.75),
    #    adjust=15,
    #   drop=FALSE
    # )+
    geom_bar(stat="identity")+
    scale_fill_manual("Substitution",values=context.colors)+
    #geom_point(position=position_jitter(width=0.025))+
    theme_classic()+
    facet_wrap(~sub_levels,ncol=6)+
    theme(#axis.text.x=element_text(size=6,color="black",
           #                        angle=90,vjust = 0.5,hjust = 1),
          axis.text.x=element_blank(),
          axis.ticks.x=element_blank(),    
          axis.text.y=element_text(size=6,color="black"),
          axis.title=element_text(size=6,color="black"),
          legend.text=element_text(size=6),
          legend.title=element_text(size=6),
          strip.text=element_text(size=6),
          strip.background = element_blank(),
          legend.key.size = unit(0.2, "cm"), 
          panel.border = element_rect(color = "black", fill = NA, size = 0.5),
          panel.spacing.x = unit(0, "cm"),
          legend.box.spacing = unit(0, "pt"), 
          legend.margin = margin(0, 0, 0, 0) )+
    ylab('Percent of single base substitutions')+
    xlab('Mutational context')
  ## full size
  ggsave("/czlab/mleventh/TCGA_phase/snv_associations/plots/kich_xa_mut_spectrum_female.png",
         width=13.15625,height=2.689343)
  ggsave("/czlab/mleventh/TCGA_phase/snv_associations/plots/kich_xa_mut_spectrum_female.pdf",
         width=13.15625,height=2.689343)
  ## no label
  ggsave("/czlab/mleventh/TCGA_phase/snv_associations/plots/kich_xa_mut_spectrum_nolabel_female.png",
         width=3.10425,height=1.15885)
  ggsave("/czlab/mleventh/TCGA_phase/snv_associations/plots/kich_xa_mut_spectrum_nolabel_female.pdf",
         width=3.10425,height=1.15885)
  
  merge.count<-merge(context.count,context.count.x,by=c("context"),all.x=TRUE)
  merge.count$N.y[is.na(merge.count$N.y)]<-0
  print(cosine(merge.count$N.x,merge.count$N.y))
  
  intersec.sample<-intersect(snvs.monosomy$Tumor_Sample_Barcode,
                             snvs.xa.male$Tumor_Sample_Barcode)
  
  context.count<-snvs.monosomy[snvs.monosomy$Tumor_Sample_Barcode%in%
                                 intersec.sample&
                                 snvs.monosomy$Variant_Type%in%c("SNP"),
                               .N,by=c("context_trin")]
  context.count$perc<-context.count$N/sum(context.count$N)
  colnames(context.count)[1]<-"context"
  context.count$sub<-stringr::str_extract(context.count$context,"[A-Z]>[A-Z]")
  context.count$plot_context<-paste0(substring(context.count$context,1,1),
                                     substring(context.count$context,3,3),
                                     substring(context.count$context,7,7))
  
  context.count.x<-snvs.xa.male[snvs.xa.male$Tumor_Sample_Barcode%in%
                                 intersec.sample&
                                  snvs.xa.male$Variant_Type%in%c("SNP"),
                               .N,by=c("context_trin")]
  context.count.x$perc<-context.count.x$N/sum(context.count.x$N)
  colnames(context.count.x)[1]<-"context"
  
  context.count.x$sub<-stringr::str_extract(context.count.x$context,"[A-Z]>[A-Z]")
  context.count.x$plot_context<-paste0(substring(context.count.x$context,1,1),
                                       substring(context.count.x$context,3,3),
                                       substring(context.count.x$context,7,7))
  
  context.colors<-c("#75fbfb","#ea3323","#ffff54","#922ee5","#75fb4d",
                    "#0000f1")
  
  context.count$sub_levels<-factor(context.count$sub,
                                   levels=c("C>A","C>G","C>T","T>A","T>C","T>G"))
  
  context.count.x$sub_levels<-factor(context.count.x$sub,
                                     levels=c("C>A","C>G","C>T","T>A","T>C","T>G"))
  
  ggplot(context.count, aes(
    y=perc,
    x=plot_context,
    fill=sub_levels
  )) +
    # geom_violin(draw_quantiles = c(0.25, 0.5, 0.75),
    #    adjust=15,
    #   drop=FALSE
    # )+
    geom_bar(stat="identity")+
    scale_fill_manual("Substitution",values=context.colors)+
    #geom_point(position=position_jitter(width=0.025))+
    theme_classic()+
    facet_wrap(~sub_levels,ncol=6)+
    theme(axis.text.x=element_text(size=6,color="black",
                              angle=90,vjust = 0.5,hjust = 1),
      #axis.text.x=element_blank(),
      axis.ticks.x=element_blank(),
      axis.text.y=element_text(size=6,color="black"),
      axis.title=element_text(size=6,color="black"),
      legend.text=element_text(size=6),
      legend.title=element_text(size=6),
      strip.text=element_text(size=6),
      strip.background = element_blank(),
      legend.key.size = unit(0.2, "cm"), 
      panel.border = element_rect(color = "black", fill = NA, size = 0.5),
      panel.spacing.x = unit(0, "cm"),
      legend.box.spacing = unit(0, "pt"), 
      legend.margin = margin(0, 0, 0, 0) )+
    ylab('Percent of single base substitutions')+
    xlab('Mutational context')
  ##full size
  ggsave("/czlab/mleventh/TCGA_phase/snv_associations/plots/kich_auto_mut_spectrum_male.png",
         width=13.15625,height=2.689343)
  ggsave("/czlab/mleventh/TCGA_phase/snv_associations/plots/kich_auto_mut_spectrum_male.pdf",
         width=13.15625,height=2.689343)
  ## fig size
  ggsave("/czlab/mleventh/TCGA_phase/snv_associations/plots/kich_auto_mut_spectrum_nolabel_male.png",
         width=3.10425,height=1.15885)
  ggsave("/czlab/mleventh/TCGA_phase/snv_associations/plots/kich_auto_mut_spectrum_nolabel_male.pdf",
         width=3.10425,height=1.15885)
  
  ggplot(context.count.x, aes(
    y=perc,
    x=plot_context,
    fill=sub_levels
  )) +
    # geom_violin(draw_quantiles = c(0.25, 0.5, 0.75),
    #    adjust=15,
    #   drop=FALSE
    # )+
    geom_bar(stat="identity")+
    scale_fill_manual("Substitution",values=context.colors)+
    #geom_point(position=position_jitter(width=0.025))+
    theme_classic()+
    facet_wrap(~sub_levels,ncol=6)+
    theme(axis.text.x=element_text(size=6,color="black",
                              angle=90,vjust = 0.5,hjust = 1),
      #axis.text.x=element_blank(),
      axis.ticks.x=element_blank(),    
      axis.text.y=element_text(size=6,color="black"),
      axis.title=element_text(size=6,color="black"),
      legend.text=element_text(size=6),
      legend.title=element_text(size=6),
      strip.text=element_text(size=6),
      strip.background = element_blank(),
      legend.key.size = unit(0.2, "cm"), 
      panel.border = element_rect(color = "black", fill = NA, size = 0.5),
      panel.spacing.x = unit(0, "cm"),
      legend.box.spacing = unit(0, "pt"), 
      legend.margin = margin(0, 0, 0, 0) )+
    ylab('Percent of single base substitutions')+
    xlab('Mutational context')
  ## full size
  ggsave("/czlab/mleventh/TCGA_phase/snv_associations/plots/kich_xa_mut_spectrum_male.png",
         width=13.15625,height=2.689343)
  ggsave("/czlab/mleventh/TCGA_phase/snv_associations/plots/kich_xa_mut_spectrum_male.pdf",
         width=13.15625,height=2.689343)
  ## no label
  ggsave("/czlab/mleventh/TCGA_phase/snv_associations/plots/kich_xa_mut_spectrum_nolabel_male.png",
         width=3.10425,height=1.15885)
  ggsave("/czlab/mleventh/TCGA_phase/snv_associations/plots/kich_xa_mut_spectrum_nolabel_male.pdf",
         width=3.10425,height=1.15885)
  
  merge.count<-merge(context.count,context.count.x,by=c("context"),all.x=TRUE)
  merge.count$N.y[is.na(merge.count$N.y)]<-0
  print(cosine(merge.count$N.x,merge.count$N.y))
}
