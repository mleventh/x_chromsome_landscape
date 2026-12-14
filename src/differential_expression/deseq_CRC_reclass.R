library(DESeq2)
library(data.table)
library(TxDb.Hsapiens.UCSC.hg38.knownGene)
library(apeglm)
library(RColorBrewer)
library(ggrepel)
library(stringr)
library(glue)
library(fgsea)
library(optparse)

min_max_scale <- function(x) {
  return ((x - min(x)) / (max(x) - min(x)))
}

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

option_list <- parse_args(OptionParser(
  usage = "%prog [options] callstat indir outdir",
  description="filter callstat file to hets",option_list=list(
    make_option(c("-v", "--verbose"), action="store_true", default=TRUE,
                help="Print extra output [default]"),
    make_option(c("-q", "--quietly"), action="store_false",
                dest="verbose", help="Print little output"),
    make_option(c("-c", "--cohort"), type="character", 
                help="cohort",
                default='CRC'))))

chrt<-option_list$cohort

for(chrt in c(chrt)){
  print(chrt)
if(chrt%in%c("CRC")){
## absolute paths are relatieve to the DFCI department of data science's clusters. 
## These were downloaded from the GDC
  load(
    glue(
      '/tcga/open-access/gdc_data_portal/tcga_GENCODE_v36_Data/rna-seq/tcga_RNA-Seq_QUANT_RData/results/TCGA-COAD_TranscriptomeProfiling_GeneExpressionQuantification.RData'))
  tpm.ov.xist.colo<-data.table(data@assays@data$unstranded)
  colnames(tpm.ov.xist.colo)<-data@colData$sample
  tpm.ov.xist.colo$gene_name<-data@rowRanges$gene_name
  
  tpm.ov.xist.colo[["chr"]]<-gsub("chr","",unlist(as.character(
    as.data.frame(data@rowRanges@seqnames)[[1]])))
  
  tpm.ov.xist.colo$start<-data@rowRanges@ranges@start
  tpm.ov.xist.colo$end<-data@rowRanges@ranges@start+data@rowRanges@ranges@width-1
  
  load(
    glue(
      '/tcga/open-access/gdc_data_portal/tcga_GENCODE_v36_Data/rna-seq/tcga_RNA-Seq_QUANT_RData/results/TCGA-READ_TranscriptomeProfiling_GeneExpressionQuantification.RData'))
  tpm.ov.xist.rect<-data.table(data@assays@data$unstranded)
  colnames(tpm.ov.xist.rect)<-data@colData$sample
  tpm.ov.xist.rect$gene_name<-data@rowRanges$gene_name
  
  tpm.ov.xist.rect[["chr"]]<-gsub("chr","",unlist(as.character(
    as.data.frame(data@rowRanges@seqnames)[[1]])))
  
  tpm.ov.xist.rect$start<-data@rowRanges@ranges@start
  tpm.ov.xist.rect$end<-data@rowRanges@ranges@start+data@rowRanges@ranges@width-1
  
  crc.overlap<-determine_anchor_overlap(tpm.ov.xist.colo,
                                        tpm.ov.xist.rect)
  overlap.exact<-crc.overlap[crc.overlap$rep1_idx==crc.overlap$rep2_idx,]
  
  tpm.ov.xist<-cbind(tpm.ov.xist.colo[overlap.exact$rep1_idx,
                                      grep("TCGA",colnames(tpm.ov.xist.colo)),
                                      with=FALSE],
                     tpm.ov.xist.rect[overlap.exact$rep2_idx,
                                      grep("TCGA",colnames(tpm.ov.xist.rect)),
                                      with=FALSE])
  
  tpm.ov.xist$gene_name<-data@rowRanges$gene_name
}else{
  load(
    glue(
      '/tcga/open-access/gdc_data_portal/tcga_GENCODE_v36_Data/rna-seq/tcga_RNA-Seq_QUANT_RData/results/TCGA-{chrt}_TranscriptomeProfiling_GeneExpressionQuantification.RData'))
  tpm.ov.xist<-data.table(data@assays@data$unstranded)
  colnames(tpm.ov.xist)<-data@colData$sample
  tpm.ov.xist$gene_name<-data@rowRanges$gene_name
  
  tpm.ov.xist[["chr"]]<-gsub("chr","",unlist(as.character(
    as.data.frame(data@rowRanges@seqnames)[[1]])))
}

tpm.ov.xist.prot<-tpm.ov.xist

gencode<-fread("references/gencode.v25.annotation.gtf")

colnames(gencode)[c(1,4,5)]<-c("chr","start","end")

gencode$gene_name<-gsub(
  'gene_name \\\"|\\"',"",
  stringr::str_extract(gencode$V9,
              'gene_name \\"[0-9A-Za-z-\\.]+'))

combined.tpm<-tpm.ov.xist.prot

## annotate for sex
participants<-dir("TCGA_terra_metadata/",pattern="participant.tsv")
participant.tables<-data.table()

for(i in 1:length(participants)){
  tmp.part<-fread(paste0("TCGA_terra_metadata/",participants[i]))
  participant.tables<-rbind(tmp.part,participant.tables,
                            fill=TRUE)
}

## annotate for aneuploidy score
aneu.score<-fread("X_chrom_deseq/arm_aneu_scores_xaiy.txt")
## minmax
aneu.score$aneuploidy_score<-min_max_scale(aneu.score$aneuploidy_score)

assignment.table<-fread("X_chrom_deseq/X_count_table_all_cohort_matrix_arm_separate_review_OV_loss_met.txt")

filtered.files<-fread("CGC_ref/TCGA_WGS_sample_decisions.tsv")
filtered.files.keep<-filtered.files[filtered.files$`Decision 1`%in%c("keep")]

december.filt<-fread("CGC_ref/TCGA_december_filter_tumors.txt")

filtered.files.keep<-filtered.files.keep[!filtered.files.keep$tumor_sample_id%in%december.filt$participant_id,]

assignment.table.crc<-assignment.table[assignment.table$cohort%in%c(chrt)&
                                         assignment.table$sample%in%filtered.files.keep$tumor_sample_id,]
assignment.table.crc$submitter<-gsub("[A-Z]+$","",
                                     assignment.table.crc$sample)

assignment.table.crc$participant<-gsub("-[0-9A-Z]+$","",
                                     assignment.table.crc$sample)

assignment.table.crc$sex<-"female"
assignment.table.crc$sex[assignment.table.crc$participant%in%
                           participant.tables$submitter_id[
                             participant.tables$gender%in%c("male")]]<-"male"

assignment.table.crc<-merge(assignment.table.crc,
                            aneu.score[,c("sample_id","aneuploidy_score")],
                            by.x="sample",by.y="sample_id")

## annotate for actual arm-level cn
if(chrt%in%c("UCEC","UCS","CESC","OV")){
  in.mat.a<-fread(glue("{chrt}/AS_CN_analyze/review/Xa_allele_frac.txt"))
  in.mat.b<-fread(glue("/{chrt}/AS_CN_analyze/review/Xi_allele_frac.txt"))
}else if(chrt%in%c("TGCT","PRAD")){
  in.mat.a<-fread(glue("{chrt}/AS_CN_analyze/review/Xa_allele_frac_male.txt"))
  in.mat.a<-in.mat.a[in.mat.a$start>=2781479&in.mat.a$end<=155701383&
                       in.mat.a$end>=2781479&in.mat.a$start<=155701383,]
  in.mat.b<-data.table()
}else{

  in.mat.a<-fread(glue("{chrt}/AS_CN_analyze/Xa_allele_frac.txt"))
  in.mat.b<-fread(glue("{chrt}/AS_CN_analyze/Xi_allele_frac.txt"))
  in.mat.a.male<-fread(glue("{chrt}/AS_CN_analyze/Xa_allele_frac_male.txt"))
  
  in.mat.a.total<-cbind(in.mat.a,in.mat.a.male[,4:ncol(in.mat.a.male),with=FALSE])
  
  in.mat.a.total[(in.mat.a.total$start<=2781479|in.mat.a.total$end>=155701383)&
                   (in.mat.a.total$end>=2781479|in.mat.a.total$start<=155701383),
                 which(colnames(in.mat.a.total)%in%colnames(in.mat.a.male)&
                         !colnames(in.mat.a.total)%in%c("chr","start","end"))]<-NA
  in.mat.a<-in.mat.a.total
  
  }

sampcols<-colnames(in.mat.a[,4:ncol(in.mat.a),with=FALSE])
in.mat.a$bin<-floor(in.mat.a$end/1e5)
in.mat.a.100kb<-in.mat.a[, lapply(.SD,median,na.rm=TRUE), by = bin,
                         .SDcols=sampcols]
xa.medians<-round(miscTools::colMedians(in.mat.a.100kb[,2:ncol(in.mat.a.100kb),
                                                 with=FALSE],
                                  na.rm=TRUE))
xa.medians.nona<-data.table(sample_id=names(xa.medians[!is.na(xa.medians)]),
                            Xa_copies=unlist(as.data.frame(
                              xa.medians[!is.na(xa.medians)])))

if(!chrt%in%c("TGCT","PRAD")){
  sampcols<-colnames(in.mat.b[,4:ncol(in.mat.b),with=FALSE])
  in.mat.b$bin<-floor(in.mat.b$end/1e5)
  in.mat.b.100kb<-in.mat.b[, lapply(.SD,median,na.rm=TRUE), by = bin,
                           .SDcols=sampcols]
  xi.medians<-round(miscTools::colMedians(in.mat.b.100kb[,2:ncol(in.mat.b.100kb),
                                                         with=FALSE],
                                          na.rm=TRUE))
  xi.medians.nona<-data.table(sample_id=names(xi.medians[!is.na(xi.medians)]),
                              Xi_copies=unlist(as.data.frame(
                                xi.medians[!is.na(xi.medians)])))
}else{
  xi.medians.nona<-data.table(sample_id=c(),Xi_copies=c())
}

assignment.table.crc.merge<-merge(assignment.table.crc,xa.medians.nona,by.x=c("sample"),
                            by.y=c("sample_id"))

if(!chrt%in%c("TGCT","PRAD")){
  assignment.table.crc<-merge(assignment.table.crc.merge,xi.medians.nona,by.x=c("sample"),
                                  by.y=c("sample_id"),all.x=TRUE)
}else{
  assignment.table.crc.merge$Xi_copies<-NA
  assignment.table.crc<-assignment.table.crc.merge
}


## annotate for molecular subtype, sanchez-vega
if(chrt%in%c("LIHC","OV","ACC","BLCA",
               "CHOL","KIRP","LUAD","LUSC",
               "MESO","PAAD","PCPG","SKCM","THCA","THYM","UVM")){
  ## from Elrott et al. 2025             
  ellrott.anno<-fread("TCGA_subtypes/ellrott_molecular_subtypes_annotated.txt")
  ellrott.anno$SUBTYPE<-ellrott.anno$Cluster_name
  assignment.table.anno<-merge(assignment.table.crc,
                               ellrott.anno[,c("sample_id",
                                          "SUBTYPE")],by.x="participant",
                               by.y="sample_id",all.x=TRUE)
  assignment.table.anno$SUBTYPE[is.na(
    assignment.table.anno$SUBTYPE)]<-"Not_Applicable"
  assignment.table.anno$SUBTYPE<-gsub("\\+|\\-","_",assignment.table.anno$SUBTYPE)
}else{
  ## from Sanchez-Vega et al. 2018
  sv.anno<-fread("TCGA_subtypes/Sanchez_vega_subtypes.txt")
  assignment.table.anno<-merge(assignment.table.crc,
                               sv.anno[,c("SAMPLE_BARCODE",
                                          "SUBTYPE")],by.x="submitter",
                               by.y="SAMPLE_BARCODE",all.x=TRUE)
  assignment.table.anno$SUBTYPE[is.na(assignment.table.anno$SUBTYPE)]<-"Not_Applicable"
  assignment.table.anno$SUBTYPE<-gsub("\\+|\\-","_",assignment.table.anno$SUBTYPE)
}

assignment.table.anno$SUBTYPE<-factor(assignment.table.anno$SUBTYPE)

assignment.table.anno.xi<-assignment.table.anno[!is.na(
  assignment.table.anno$Xi_copies),]

## limit to just "flat" copy number profiles of X
if(chrt%in%c("CRC")){
  assignment.table.anno<-assignment.table.anno[(assignment.table.anno$`Gain of Xa`==1|
                                                 rowSums(assignment.table.anno[,grep("Xa |Xi |Xap|Xaq|Xa$|Xi$",
                                                                                     colnames(assignment.table.anno)),
                                                                               with=FALSE])==0|
                                                 assignment.table.anno$`Arm-level Xa gain`==1)&
                                                 !assignment.table.anno$SUBTYPE%in%c("MSI","POLE")]
  
  assignment.table.anno.xi<-assignment.table.anno.xi[
    (assignment.table.anno.xi$`Loss of Xi`==1|
      rowSums(assignment.table.anno.xi[,grep("Xa |Xi |Xap|Xaq|Xa$|Xi$",
                                             colnames(assignment.table.anno.xi)),
                                       with=FALSE])==0|
      assignment.table.anno.xi$`Gain of Xi`==1|
      assignment.table.anno.xi$`Arm-level Xi loss`==1|
      assignment.table.anno.xi$`Arm-level Xa gain`==1)&
      !assignment.table.anno.xi$SUBTYPE%in%c("MSI","POLE")]
}else{
  assignment.table.anno<-assignment.table.anno[assignment.table.anno$`Gain of Xa`==1|
                                        rowSums(assignment.table.anno[,grep("Xa |Xi |Xap|Xaq|Xa$|Xi$",
                                                        colnames(assignment.table.anno)),
                                                                      with=FALSE])==0|
                                          assignment.table.anno$`Arm-level Xa gain`==1]
  
  assignment.table.anno.xi<-assignment.table.anno.xi[
    assignment.table.anno.xi$`Loss of Xi`==1|
      rowSums(assignment.table.anno.xi[,grep("Xa |Xi |Xap|Xaq|Xa$|Xi$",
                                          colnames(assignment.table.anno.xi)),
                                    with=FALSE])==0|
      assignment.table.anno.xi$`Gain of Xi`==1|
      assignment.table.anno.xi$`Arm-level Xi loss`==1|
      assignment.table.anno.xi$`Arm-level Xa gain`==1]
}

tpm.interest<-combined.tpm[,colnames(combined.tpm)%in%
                             c(assignment.table.anno$sample
                             ),with=FALSE]

tpm.interest.xi<-combined.tpm[,colnames(combined.tpm)%in%
                             c(assignment.table.anno.xi$sample
                             ),with=FALSE]

sample.table<-assignment.table.anno[,c("sample","SUBTYPE","aneuploidy_score",
                                    "Xa_copies","sex")]
sample.table.order<-sample.table[match(colnames(tpm.interest),
                                       sample.table$sample)]
tpm.interest.order<-tpm.interest[,match(sample.table.order$sample,
                                        colnames(tpm.interest)),with=FALSE]

sample.df<-as.data.frame(sample.table.order)
sample.df$aneuploidy_score<-as.numeric(sample.df$aneuploidy_score)
sample.df$sex<-factor(sample.df$sex)
sample.df$Xa_copies<-as.numeric(sample.df$Xa_copies)

sample.table.xi<-assignment.table.anno.xi[,c("sample","SUBTYPE","aneuploidy_score",
                                       "Xi_copies")]
sample.table.order.xi<-sample.table.xi[match(colnames(tpm.interest.xi),
                                       sample.table.xi$sample)]
tpm.interest.order.xi<-tpm.interest.xi[,match(sample.table.order.xi$sample,
                                        colnames(tpm.interest.xi)),with=FALSE]

sample.df.xi<-as.data.frame(sample.table.order.xi)
sample.df.xi$aneuploidy_score<-as.numeric(sample.df.xi$aneuploidy_score)
sample.df.xi$Xi_copies<-as.numeric(sample.df.xi$Xi_copies)

if(nrow(sample.df)>2){
if(length(unique(sample.df$SUBTYPE[!sample.df$SUBTYPE%in%c(
  "Not_Applicable")]))>1&
   length(unique(sample.df$sex))>1){
  dds <- DESeqDataSetFromMatrix(countData=tpm.interest.order,
                                colData=sample.df, 
                                design=~Xa_copies+aneuploidy_score+sex)
}else if(length(unique(sample.df$SUBTYPE[!sample.df$SUBTYPE%in%c(
  "Not_Applicable")]))>1&
         length(unique(sample.df$sex))==1){
  dds <- DESeqDataSetFromMatrix(countData=tpm.interest.order,
                                colData=sample.df, 
                                design=~Xa_copies+aneuploidy_score)
}else if(length(unique(sample.df$SUBTYPE[!sample.df$SUBTYPE%in%c(
  "Not_Applicable")]))==1&
         length(unique(sample.df$sex))>1){
  dds <- DESeqDataSetFromMatrix(countData=tpm.interest.order,
                                colData=sample.df, 
                                design=~Xa_copies+sex+aneuploidy_score)
}else{
  dds <-DESeqDataSetFromMatrix(countData=tpm.interest.order,
                               colData=sample.df, 
                               design=~Xa_copies+aneuploidy_score)
}
dds <- DESeq(dds)

dir.create("X_chrom_deseq/nomol/")
saveRDS(dds,paste0(
  "X_chrom_deseq/nomol/",chrt,"_Xa_copies_sex_aneu_flat.rds"))
print(resultsNames(dds))
perturbations<-c("CRC Xa gain")
fig.label<-c("Xa_copies")

res <- results(dds,name=paste0("Xa_copies"))

resLFC <- lfcShrink(dds, coef=paste0("Xa_copies"),type="apeglm")

lfc.table<-as.data.frame(resLFC)

lfc.table$hgnc_symbol<-tpm.ov.xist.prot$gene_name


write.table(lfc.table,
            file=paste0("X_chrom_deseq/nomol/shrink_LFC_results_",
                        "_Xa_CN_covar_absolute_aneu_sex_",chrt,"_flat.txt"),
            sep='\t',quote=F,row.names=F)

lfc.table<-fread(paste0("X_chrom_deseq/nomol/shrink_LFC_results_",
                        "_Xa_CN_covar_absolute_aneu_sex_",chrt,"_flat.txt"))


lfc.labeled<-lfc.table[!is.na(lfc.table$padj),]
lfc.sig<-lfc.labeled[lfc.labeled$padj<0.1&abs(lfc.labeled$log2FoldChange)>1,]
lfc.upreg<-lfc.labeled[lfc.labeled$padj<0.1&lfc.labeled$log2FoldChange>1,]
lfc.downreg<-lfc.labeled[lfc.labeled$padj<0.1&lfc.labeled$log2FoldChange<(-1),]

ggplot(data=lfc.labeled, aes(y=-log10(padj),
                             x=log2FoldChange
                             #color=label
)) +
  geom_point(stat="identity",alpha=0.1) +
  geom_point(data=lfc.downreg,aes(y=-log10(padj),x=log2FoldChange),colour="blue")+
  geom_point(data=lfc.upreg,
             aes(y=-log10(padj),x=log2FoldChange),colour="red")+
  #labs(color = "RBP target\n") +
  geom_hline(aes(yintercept=(-log10(0.1))), colour="red", linetype="dashed")+
  geom_vline(aes(xintercept=1), colour="red", linetype="dashed")+
  geom_vline(aes(xintercept=-1), colour="red", linetype="dashed")+
  theme_classic()+
  geom_text_repel(data=lfc.downreg,aes(label=hgnc_symbol),
                  size=6,max.overlaps=15)+
  geom_text_repel(data=lfc.upreg,aes(label=hgnc_symbol),
                  size=6,max.overlaps=15)+
  theme(legend.position = "none")+
  theme(axis.text=element_text(size=16,color="black"),
        axis.title=element_text(size=18,color="black"))+
  xlab(paste0('log2 fold change per Xa copy'))+
  ylab('negative log10 FDR-adjusted p-value')
ggsave(paste0("X_chrom_deseq/nomol/Xa_CN_aneu_sex_",chrt,"_flat.pdf"),width=10,height=7)
ggsave(paste0("X_chrom_deseq/nomol/Xa_CN_aneu_sex_",chrt,"_flat.png"),width=10,height=7)

lfc.labeled<-lfc.table[!is.na(lfc.table$padj)&
                         lfc.table$hgnc_symbol%in%gencode$gene_name[
                           gencode$chr%in%c("chrX")],]
lfc.sig<-lfc.labeled[lfc.labeled$padj<0.1&abs(lfc.labeled$log2FoldChange)>1,]
lfc.upreg<-lfc.labeled[lfc.labeled$padj<0.1&lfc.labeled$log2FoldChange>1,]
lfc.downreg<-lfc.labeled[lfc.labeled$padj<0.1&lfc.labeled$log2FoldChange<(-1),]

ggplot(data=lfc.labeled, aes(y=-log10(padj),
                             x=log2FoldChange
                             #color=label
)) +
  geom_point(stat="identity",alpha=0.1) +
  geom_point(data=lfc.downreg,aes(y=-log10(padj),x=log2FoldChange),colour="blue")+
  geom_point(data=lfc.upreg,
             aes(y=-log10(padj),x=log2FoldChange),colour="red")+
  #labs(color = "RBP target\n") +
  geom_hline(aes(yintercept=(-log10(0.1))), colour="red", linetype="dashed")+
  geom_vline(aes(xintercept=1), colour="red", linetype="dashed")+
  geom_vline(aes(xintercept=-1), colour="red", linetype="dashed")+
  theme_classic()+
  geom_text_repel(data=lfc.downreg,aes(label=hgnc_symbol),
                  size=6,max.overlaps=15)+
  geom_text_repel(data=lfc.upreg,aes(label=hgnc_symbol),
                  size=6,max.overlaps=15)+
  theme(legend.position = "none")+
  theme(axis.text=element_text(size=16,color="black"),
        axis.title=element_text(size=18,color="black"))+
  xlab(paste0('log2 fold change per Xa copy'))+
  ylab('negative log10 FDR-adjusted p-value')
ggsave(paste0("X_chrom_deseq/nomol/Xa_CN_x_only_aneu_sex_",chrt,"_flat.pdf"),width=10,height=7)
ggsave(paste0("X_chrom_deseq/nomol/Xa_CN_x_only_aneu_sex_",chrt,"_flat.png"),width=10,height=7)

lfc.labeled<-lfc.table[!is.na(lfc.table$padj)&
                         lfc.table$hgnc_symbol%in%gencode$gene_name[
                           !gencode$chr%in%c("chrX")],]
lfc.sig<-lfc.labeled[lfc.labeled$padj<0.1&abs(lfc.labeled$log2FoldChange)>1,]
lfc.upreg<-lfc.labeled[lfc.labeled$padj<0.1&lfc.labeled$log2FoldChange>1,]
lfc.downreg<-lfc.labeled[lfc.labeled$padj<0.1&lfc.labeled$log2FoldChange<(-1),]

ggplot(data=lfc.labeled, aes(y=-log10(padj),
                             x=log2FoldChange
                             #color=label
)) +
  geom_point(stat="identity",alpha=0.1) +
  geom_point(data=lfc.downreg,aes(y=-log10(padj),x=log2FoldChange),colour="blue")+
  geom_point(data=lfc.upreg,
             aes(y=-log10(padj),x=log2FoldChange),colour="red")+
  #labs(color = "RBP target\n") +
  geom_hline(aes(yintercept=(-log10(0.1))), colour="red", linetype="dashed")+
  geom_vline(aes(xintercept=1), colour="red", linetype="dashed")+
  geom_vline(aes(xintercept=-1), colour="red", linetype="dashed")+
  theme_classic()+
  geom_text_repel(data=lfc.downreg,aes(label=hgnc_symbol),
                  size=6,max.overlaps=15)+
  geom_text_repel(data=lfc.upreg,aes(label=hgnc_symbol),
                  size=6,max.overlaps=15)+
  theme(legend.position = "none")+
  theme(axis.text=element_text(size=16,color="black"),
        axis.title=element_text(size=18,color="black"))+
  xlab(paste0('log2 fold change per Xa copy'))+
  ylab('negative log10 FDR-adjusted p-value')
ggsave(paste0("X_chrom_deseq/november_freeze/Xa_CN_no_x_aneu_sex_",chrt,"_flat.pdf"),width=10,height=7)
ggsave(paste0("X_chrom_deseq/november_freeze/Xa_CN_no_x_aneu_sex_",chrt,"_flat.png"),width=10,height=7)

## pathway enrichment
collected.pathways<-data.table(pathway="")

traj.df<-fread(paste0("X_chrom_deseq/nomol/shrink_LFC_results_",
                      "_Xa_CN_covar_absolute_aneu_sex_",chrt,"_flat.txt"))

traj.sig<-traj.df[
  !is.na(traj.df$padj)]
traj.sig<-traj.sig[order(traj.sig$log2FoldChange)]

ranks<-traj.sig$log2FoldChange

ranks[is.infinite(ranks)]<-.Machine$double.xmax
names(ranks)<-traj.sig$hgnc_symbol
ranks<-ranks[!duplicated(names(ranks))]
ranks<-ranks[!is.na(names(ranks))]

pathways<-gmtPathways("references/Reactome_Pathways_2024.txt")
names(pathways)<-gsub(" R-HSA-[0-9]+","",names(pathways))
names(pathways)<-gsub(" \\(GO:[0-9]+\\)","",names(pathways))

set.seed(42)
fgseaRes <- fgsea(pathways, ranks,nproc=1,
                  minSize=5,maxSize=500)
print(min(fgseaRes$padj,na.rm=TRUE))

fgsea.sig<-fgseaRes[fgseaRes$padj<0.1,]
fgsea.sig$group<-chrt

for(i in 1:nrow(fgsea.sig)){
  fgseaRes$leading_edge[i]<-paste(unlist(fgseaRes$leadingEdge[i]),
                                  collapse=",")
}

fgseaRes<-fgseaRes[,!which(colnames(fgseaRes)%in%c("leadingEdge")),
                   with=FALSE]

write.table(fgseaRes[order(fgseaRes$padj),],
            paste0("X_chrom_deseq/nomol/",
                   chrt,"_xa_gain_enriched_pathways_sorted_aneu_sex_flat.txt"),
            sep='\t',quote=F,row.names=F)


pathway.plot.dt<-rbind(fgsea.sig)

pathway.plot.dt<-pathway.plot.dt[!is.na(pathway.plot.dt$group)
                                 &pathway.plot.dt$padj<0.1
]
if(nrow(pathway.plot.dt)>0){
  pathway.plot.order<-pathway.plot.dt[order(-abs(pathway.plot.dt$NES)),]
  
  pathway.plot.order$total_pathway_size<-0
  pathway.plot.order$lead_size<-0
  
  
  for(i in 1:nrow(pathway.plot.order)){
    pathway.plot.order$total_pathway_size[i]<-length(pathways[[
      pathway.plot.order$pathway[i]]])
    pathway.plot.order$lead_size[i]<-length(strsplit(unlist(
      pathway.plot.order$leadingEdge[[i]]),","))
  }
  
  pathway.plot.order$size_proportion<-(
    pathway.plot.order$lead_size/
      pathway.plot.order$total_pathway_size)
  
  colnames(pathway.plot.order)[
    ncol(pathway.plot.order)]<-"Proportion of enriched genes in pathway"
  
  colnames(pathway.plot.order)[
    colnames(pathway.plot.order)%in%c(
      "Proportion of enriched genes in pathway")]<-"Proportion of enriched\ngenes in pathway"
  
  pathway.plot.order$group<-gsub("_"," ",
                                 pathway.plot.order$group)
  
  if(nrow(pathway.plot.order)>40){
    pathway.plot.order<-pathway.plot.order[order(-abs(pathway.plot.order$NES)),
    ][1:40,]
  }
  
  ggplot(pathway.plot.order, aes(y=reorder(pathway,
                                                       NES), x=NES,
  )) + 
    geom_point(aes(colour=-log10(padj),size=`Proportion of enriched\ngenes in pathway`))+
    # scale_colour_gradient2(low = scales::muted("blue"),
    #                        mid = "white",
    #                        high = scales::muted("red"),
    # )+
    scale_colour_gradient2(low = scales::muted("red"),
                           #mid = "white",
                           high = scales::muted("blue")
    )+
    #geom_vline(xintercept=1,color="red",linetype="dashed")+
    #facet_wrap(~group,scale="free_x",ncol=1)+
    theme_classic()+
    theme(axis.text=element_text(size=16,color="black"),
          axis.title=element_text(size=16),
          legend.text=element_text(size=16),
          strip.text=element_text(size=16),
          legend.title=element_text(size=16))+
    xlab('Normalized enrichment score')+
    ylab('enriched pathways')+
    xlim(-2.5,2.5)
  ggsave(paste0(
    "X_chrom_deseq/nomol/",chrt,
    "_Xa_gain_enriched_pathways_flat.pdf"),
    width=14,height=12)
  ggsave(paste0(
    "X_chrom_deseq/nomol/",chrt,
    "_Xa_gain_enriched_pathways_flat.png"),
    width=14,height=12)
}
}



## Xi
if(nrow(sample.df.xi)>2){
if(!chrt%in%c("TGCT","PRAD")){
  
  if(chrt%in%c("MESO")){
    dds<-DESeqDataSetFromMatrix(countData=tpm.interest.order.xi,
                                colData=sample.df.xi, 
                                design=~Xi_copies+aneuploidy_score)
  }else{
    if(length(unique(sample.df.xi$SUBTYPE[
      !sample.df.xi$SUBTYPE%in%c("Not_Applicable")]))>1){
      dds <- DESeqDataSetFromMatrix(countData=tpm.interest.order.xi,
                                    colData=sample.df.xi, 
                                    design=~Xi_copies+aneuploidy_score)
    }else{
      dds <- DESeqDataSetFromMatrix(countData=tpm.interest.order.xi,
                                    colData=sample.df.xi, 
                                    design=~Xi_copies+aneuploidy_score)
    }
  }
dds <- DESeq(dds)

saveRDS(dds,paste0(
  "X_chrom_deseq/nomol/",chrt,"_Xi_copies_sex_aneu_flat.rds"))
print(resultsNames(dds))
perturbations<-c(paste0(chrt," Xi gain"))
fig.label<-c("Xi_copies")

res <- results(dds,name=paste0("Xi_copies"))

resLFC <- lfcShrink(dds, coef=paste0("Xi_copies"),type="apeglm")

lfc.table<-as.data.frame(resLFC)

lfc.table$hgnc_symbol<-tpm.ov.xist.prot$gene_name


write.table(lfc.table,
            file=paste0("X_chrom_deseq/nomol/shrink_LFC_results_",
                        "_Xi_CN_covar_absolute_aneu_sex_",chrt,"_flat.txt"),
            sep='\t',quote=F,row.names=F)

lfc.table<-fread(paste0("X_chrom_deseq/nomol/shrink_LFC_results_",
                        "_Xi_CN_covar_absolute_aneu_sex_",chrt,"_flat.txt"))


lfc.labeled<-lfc.table[!is.na(lfc.table$padj),]
lfc.sig<-lfc.labeled[lfc.labeled$padj<0.1&abs(lfc.labeled$log2FoldChange)>1,]
lfc.upreg<-lfc.labeled[lfc.labeled$padj<0.1&lfc.labeled$log2FoldChange>1,]
lfc.downreg<-lfc.labeled[lfc.labeled$padj<0.1&lfc.labeled$log2FoldChange<(-1),]

ggplot(data=lfc.labeled, aes(y=-log10(padj),
                             x=log2FoldChange
                             #color=label
)) +
  geom_point(stat="identity",alpha=0.1) +
  geom_point(data=lfc.downreg,aes(y=-log10(padj),x=log2FoldChange),colour="blue")+
  geom_point(data=lfc.upreg,
             aes(y=-log10(padj),x=log2FoldChange),colour="red")+
  #labs(color = "RBP target\n") +
  geom_hline(aes(yintercept=(-log10(0.1))), colour="red", linetype="dashed")+
  geom_vline(aes(xintercept=1), colour="red", linetype="dashed")+
  geom_vline(aes(xintercept=-1), colour="red", linetype="dashed")+
  theme_classic()+
  geom_text_repel(data=lfc.downreg,aes(label=hgnc_symbol),
                  size=6,max.overlaps=15)+
  geom_text_repel(data=lfc.upreg,aes(label=hgnc_symbol),
                  size=6,max.overlaps=15)+
  theme(legend.position = "none")+
  theme(axis.text=element_text(size=16,color="black"),
        axis.title=element_text(size=18,color="black"))+
  xlab(paste0('log2 fold change per Xi copy'))+
  ylab('negative log10 FDR-adjusted p-value')
ggsave(paste0("X_chrom_deseq/nomol/Xi_CN_aneu_sex_",chrt,"_flat.pdf"),width=10,height=7)
ggsave(paste0("X_chrom_deseq/nomol/Xi_CN_aneu_sex_",chrt,"_flat.png"),width=10,height=7)

lfc.labeled<-lfc.table[!is.na(lfc.table$padj)&
                         lfc.table$hgnc_symbol%in%gencode$gene_name[
                           gencode$chr%in%c("chrX")],]
lfc.sig<-lfc.labeled[lfc.labeled$padj<0.1&abs(lfc.labeled$log2FoldChange)>1,]
lfc.upreg<-lfc.labeled[lfc.labeled$padj<0.1&lfc.labeled$log2FoldChange>1,]
lfc.downreg<-lfc.labeled[lfc.labeled$padj<0.1&lfc.labeled$log2FoldChange<(-1),]

ggplot(data=lfc.labeled, aes(y=-log10(padj),
                             x=log2FoldChange
                             #color=label
)) +
  geom_point(stat="identity",alpha=0.1) +
  geom_point(data=lfc.downreg,aes(y=-log10(padj),x=log2FoldChange),colour="blue")+
  geom_point(data=lfc.upreg,
             aes(y=-log10(padj),x=log2FoldChange),colour="red")+
  #labs(color = "RBP target\n") +
  geom_hline(aes(yintercept=(-log10(0.1))), colour="red", linetype="dashed")+
  geom_vline(aes(xintercept=1), colour="red", linetype="dashed")+
  geom_vline(aes(xintercept=-1), colour="red", linetype="dashed")+
  theme_classic()+
  geom_text_repel(data=lfc.downreg,aes(label=hgnc_symbol),
                  size=6,max.overlaps=15)+
  geom_text_repel(data=lfc.upreg,aes(label=hgnc_symbol),
                  size=6,max.overlaps=15)+
  theme(legend.position = "none")+
  theme(axis.text=element_text(size=16,color="black"),
        axis.title=element_text(size=18,color="black"))+
  xlab(paste0('log2 fold change per Xi copy'))+
  ylab('negative log10 FDR-adjusted p-value')
ggsave(paste0("X_chrom_deseq/nomol/Xi_CN_x_only_aneu_sex_",chrt,"_flat.pdf"),width=10,height=7)
ggsave(paste0("X_chrom_deseq/nomol/Xi_CN_x_only_aneu_sex_",chrt,"_flat.png"),width=10,height=7)

lfc.labeled<-lfc.table[!is.na(lfc.table$padj)&
                         lfc.table$hgnc_symbol%in%gencode$gene_name[
                           !gencode$chr%in%c("chrX")],]
lfc.sig<-lfc.labeled[lfc.labeled$padj<0.1&abs(lfc.labeled$log2FoldChange)>1,]
lfc.upreg<-lfc.labeled[lfc.labeled$padj<0.1&lfc.labeled$log2FoldChange>1,]
lfc.downreg<-lfc.labeled[lfc.labeled$padj<0.1&lfc.labeled$log2FoldChange<(-1),]

ggplot(data=lfc.labeled, aes(y=-log10(padj),
                             x=log2FoldChange
                             #color=label
)) +
  geom_point(stat="identity",alpha=0.1) +
  geom_point(data=lfc.downreg,aes(y=-log10(padj),x=log2FoldChange),colour="blue")+
  geom_point(data=lfc.upreg,
             aes(y=-log10(padj),x=log2FoldChange),colour="red")+
  #labs(color = "RBP target\n") +
  geom_hline(aes(yintercept=(-log10(0.1))), colour="red", linetype="dashed")+
  geom_vline(aes(xintercept=1), colour="red", linetype="dashed")+
  geom_vline(aes(xintercept=-1), colour="red", linetype="dashed")+
  theme_classic()+
  geom_text_repel(data=lfc.downreg,aes(label=hgnc_symbol),
                  size=6,max.overlaps=15)+
  geom_text_repel(data=lfc.upreg,aes(label=hgnc_symbol),
                  size=6,max.overlaps=15)+
  theme(legend.position = "none")+
  theme(axis.text=element_text(size=16,color="black"),
        axis.title=element_text(size=18,color="black"))+
  xlab(paste0('log2 fold change per Xi copy'))+
  ylab('negative log10 FDR-adjusted p-value')
ggsave(paste0("X_chrom_deseq/nomol/Xi_CN_no_x_aneu_sex_",chrt,"_flat.pdf"),width=10,height=7)
ggsave(paste0("X_chrom_deseq/nomol/Xi_CN_no_x_aneu_sex_",chrt,"_flat.png"),width=10,height=7)

## pathway enrichment
collected.pathways<-data.table(pathway="")

traj.df<-fread(paste0("X_chrom_deseq/nomol/shrink_LFC_results_",
                      "_Xi_CN_covar_absolute_aneu_sex_",chrt,"_flat.txt"))

traj.sig<-traj.df[
  !is.na(traj.df$padj)]
traj.sig<-traj.sig[order(traj.sig$log2FoldChange)]

ranks<-traj.sig$log2FoldChange

ranks[is.infinite(ranks)]<-.Machine$double.xmax
names(ranks)<-traj.sig$hgnc_symbol
ranks<-ranks[!duplicated(names(ranks))]
ranks<-ranks[!is.na(names(ranks))]

pathways<-gmtPathways("references/Reactome_Pathways_2024.txt")
names(pathways)<-gsub(" R-HSA-[0-9]+","",names(pathways))
names(pathways)<-gsub(" \\(GO:[0-9]+\\)","",names(pathways))

set.seed(42)
fgseaRes <- fgsea(pathways, ranks,nproc=1,
                  minSize=5,maxSize=500)
print(min(fgseaRes$padj,na.rm=TRUE))

fgsea.sig<-fgseaRes[fgseaRes$padj<0.1,]
fgsea.sig$group<-chrt

for(i in 1:nrow(fgsea.sig)){
  fgseaRes$leading_edge[i]<-paste(unlist(fgseaRes$leadingEdge[i]),
                                  collapse=",")
}

fgseaRes<-fgseaRes[,!which(colnames(fgseaRes)%in%c("leadingEdge")),
                   with=FALSE]

write.table(fgseaRes[order(fgseaRes$padj),],
            paste0("X_chrom_deseq/nomol/",
                   chrt,"_xi_gain_enriched_pathways_sorted_aneu_sex_flat.txt"),
            sep='\t',quote=F,row.names=F)

pathway.plot.dt<-rbind(fgsea.sig)

if(nrow(pathway.plot.dt)>0){
  
  pathway.plot.dt<-pathway.plot.dt[!is.na(pathway.plot.dt$group)
                                   &pathway.plot.dt$padj<0.1
  ]
  pathway.plot.order<-pathway.plot.dt[order(-abs(pathway.plot.dt$NES)),]
  
  pathway.plot.order$total_pathway_size<-0
  pathway.plot.order$lead_size<-0
  
  for(i in 1:nrow(pathway.plot.order)){
    pathway.plot.order$total_pathway_size[i]<-length(pathways[[
      pathway.plot.order$pathway[i]]])
    pathway.plot.order$lead_size[i]<-length(strsplit(unlist(
      pathway.plot.order$leadingEdge[[i]]),","))
  }
  
  pathway.plot.order$size_proportion<-(
    pathway.plot.order$lead_size/
      pathway.plot.order$total_pathway_size)
  
  colnames(pathway.plot.order)[
    ncol(pathway.plot.order)]<-"Proportion of enriched genes in pathway"
  
  colnames(pathway.plot.order)[
    colnames(pathway.plot.order)%in%c(
      "Proportion of enriched genes in pathway")]<-"Proportion of enriched\ngenes in pathway"
  
  pathway.plot.order$group<-gsub("_"," ",
                                 pathway.plot.order$group)
  
  if(nrow(pathway.plot.order)>40){
    pathway.plot.order<-pathway.plot.order[order(-abs(pathway.plot.order$NES)),
                                           ][1:40,]
  }
  
  ggplot(pathway.plot.order, aes(y=reorder(pathway,
                                           NES), x=NES,
  )) + 
    geom_point(aes(colour=-log10(padj),size=`Proportion of enriched\ngenes in pathway`))+
    # scale_colour_gradient2(low = scales::muted("blue"),
    #                        mid = "white",
    #                        high = scales::muted("red"),
    # )+
    scale_colour_gradient2(low = scales::muted("red"),
                           #mid = "white",
                           high = scales::muted("blue")
    )+
    #geom_vline(xintercept=1,color="red",linetype="dashed")+
    facet_wrap(~group,scale="free_x",ncol=1)+
    theme_classic()+
    theme(axis.text=element_text(size=16,color="black"),
          axis.title=element_text(size=16),
          legend.text=element_text(size=16),
          strip.text=element_text(size=16),
          legend.title=element_text(size=16))+
    xlab('Normalized enrichment score')+
    ylab('enriched pathways')+
    xlim(-2.5,2.5)
  ggsave(paste0(
    "X_chrom_deseq/nomol/",chrt,
    "_Xi_gain_enriched_pathways_flat.pdf"),
    width=14,height=12)
  ggsave(paste0(
    "/X_chrom_deseq/nomol/",chrt,
    "_Xi_gain_enriched_pathways_flat.png"),
    width=14,height=12)
}
}
}
}