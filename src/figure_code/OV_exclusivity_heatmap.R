library(data.table)
library(ggplot2)
library(ggrepel)
library(DESeq2)
library(ComplexHeatmap)
library(glue)

# determine_anchor_overlap <- function(rep1_anchor, rep2_anchor, max_gap = -1L) {
#   rep1_ranges <- GenomicRanges::makeGRangesFromDataFrame(rep1_anchor)
#   rep2_ranges <- GenomicRanges::makeGRangesFromDataFrame(rep2_anchor)
#   
#   # adjust seq levels
#   chr.sizes<-fread("/czdata/References/GRCh38/ChrArms.txt")
#   chr.sizes$chrom<-gsub("chr|p|q","",chr.sizes$label)
#   
#   megabase.bins<-data.table()
#   for(chr in unique(chr.sizes$chrom)){
#     bin.df<-data.table(chr=chr,start=seq(1,max(chr.sizes$right[
#       chr.sizes$chrom%in%c(chr)])-1e6,
#       by=1e6),
#       end=seq(1e6,max(chr.sizes$right[chr.sizes$chrom%in%c(chr)]),
#               by=1e6))
#     megabase.bins<-rbind(megabase.bins,bin.df)
#   }
#   
#   auto.counts<-megabase.bins[!megabase.bins$chr%in%c("X","Y")]
#   auto.counts$count<-0
#   
#   if(cohort%in%c("UCEC","OV","UCS","CESC")){
#     seg.assign<-fread(glue(
#       "/czlab/mleventh/TCGA_phase/{cohort}/RNA_correct_phase/review/recover/CN_Xi_Xa_annotated_segments.txt"))
#   }else{
#     seg.assign<-fread(glue(
#       "/czlab/mleventh/TCGA_phase/{cohort}/RNA_correct_phase/review/recover/CN_Xi_Xa_annotated_segments_withmale_phase.txt"))
#   }
#   
#   ov.pur.ploid<-fread(glue("/czdata/mleventh/TCGA_terra_metadata/abs_review/{cohort}_review.tsv"))
#   
#   if(c("abs2_manual_review_ploidy")%in%colnames(ov.pur.ploid)){
#     ov.pur.ploid$abs2_ploidy_WGS<-as.numeric(ov.pur.ploid$abs2_manual_review_ploidy)
#     ov.pur.ploid$abs2_purity_WGS<-as.numeric(ov.pur.ploid$abs2_manual_review_purity)
#   }
#   ov.pur.ploid<-ov.pur.ploid[!duplicated(ov.pur.ploid$tumor_submitter_id)]
#   
#   # seg.assign.ploid<-merge(seg.assign,ov.pur.ploid[,c(
#   #   "tumor_submitter_id","abs2_ploidy_WGS"),with=FALSE],
#   #                         by.x=c("sample_id"),by.y=c("tumor_submitter_id"))
#   
#   loh.segs<-seg.assign[(round(seg.assign$A_corr)>0&round(seg.assign$B_corr)==0)|
#                          (round(seg.assign$B_corr)>0&round(seg.assign$A_corr)==0)]
#   overlap.dat<-as.data.table(determine_anchor_overlap(auto.counts,loh.segs))
#   
#   site.count<-overlap.dat[,.N,by=c("rep1_idx")]
#   
#   auto.counts$count[site.count$rep1_idx]<-site.count$N
#   auto.counts$perc<-auto.counts$count/length(unique(seg.assign$sample_id))
#   
#   auto.counts$cohort<-cohort
#   seq_levels_r1 <- GenomeInfoDb::seqlevels(rep1_ranges)
#   seq_levels_r2 <- GenomeInfoDb::seqlevels(rep2_ranges)
#   combined_seq_levels <- stringr::str_sort(union(seq_levels_r1,
#                                                  seq_levels_r2))
#   GenomeInfoDb::seqlevels(rep1_ranges) <- combined_seq_levels
#   GenomeInfoDb::seqlevels(rep2_ranges) <- combined_seq_levels
#   
#   # get overlap between replicates, accept 1000 bp gap
#   overlap_df <- data.frame(GenomicRanges::findOverlaps(rep1_ranges,
#                                                        rep2_ranges,
#                                                        maxgap = max_gap))
#   colnames(overlap_df) <- c("rep1_idx", "rep2_idx")
#   return(overlap_df)
# }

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


hypergeom_test<-function(x,m,n,k){
  # x: number of successes
  # m: number of successes in population
  # n: size of population
  # k: number of draws
  return(1-phyper(x-1,m,n-m,k))
}

gencode<-fread("/czdata/References/GRCh38/gencode/gencode.v25.annotation.gtf")

colnames(gencode)[c(1,4,5)]<-c("chr","start","end")

gencode$gene_name<-gsub(
  'gene_name \\\"|\\"',"",
  stringr::str_extract(gencode$V9,
                       'gene_name \\"[0-9A-Za-z-\\.]+'))

gencode$gene_type<-gsub(
  'gene_type \\\"|\\"',"",
  stringr::str_extract(gencode$V9,
                       'gene_type \\"[0-9A-Za-z-\\._]+'))

## just plot the counts of the individual tumor suppresors ya dink
dds<-readRDS("/czlab/mleventh/TCGA_phase/X_chrom_deseq/nomol/OV_Xi_copies_sex_aneu_flat.rds")

deseq.res<-fread("/czlab/mleventh/TCGA_phase/X_chrom_deseq/nomol/shrink_LFC_results__Xi_CN_covar_absolute_aneu_sex_OV_flat.txt")

# andylist<-fread("CGC_ref/merged_driver_table.tsv")
andylist<-fread("CGC_ref/Oncogene_list_cancerGeneList.tsv")
oncogene<-andylist[andylist$`Gene Type`%in%c("TSG")&
                     andylist$`Core Cancer Gene`==1]

# ov.x.tsgs<-andylist[#(andylist$OV_Andy|andylist$OV_PanCan)&
#   grepl("X",andylist$`Chr Band`)&
#     andylist$`Role in Cancer CGC`%in%c("TSG","TSG, fusion")]

ov.x.tsgs<-andylist[andylist$`Gene Type`%in%c("TSG","ONCOGENE_AND_TSG")&
                      andylist$`Core Cancer Gene`==1&
                      andylist$`Hugo Symbol`%in%gencode$gene_name[
                        gencode$chr%in%c("chrX")]]

sig.res<-deseq.res[deseq.res$padj<0.1&deseq.res$hgnc_symbol%in%ov.x.tsgs$`Hugo Symbol`,]

gene.idx<-which(deseq.res$hgnc_symbol%in%sig.res$hgnc_symbol)
sub.genes<-deseq.res$hgnc_symbol[gene.idx]

total.count.dat<-data.table()
for(i in 1:length(gene.idx)){
  d <- plotCounts(dds, gene=gene.idx[i], intgroup="Xi_copies", 
                  returnData=TRUE)
  d$gene<-sub.genes[i]
  
  total.count.dat<-rbind(total.count.dat,d)
}

## then plot mutual exclusivity of losses on Xi, gains of Xa, and mutations in those genes

cohort<-c("OV")

arm.dist<-data.table()
ov.pur.ploid<-data.table()

ov.pur.ploid.tmp<-fread(glue("/czdata/mleventh/TCGA_terra_metadata/abs_review/{cohort}_review.tsv"))
ov.pur.ploid.tmp$cohort<-cohort
if(c("abs2_manual_review_ploidy")%in%colnames(ov.pur.ploid.tmp)){
  ov.pur.ploid.tmp$abs2_ploidy_WGS<-as.numeric(ov.pur.ploid.tmp$abs2_manual_review_ploidy)
  ov.pur.ploid.tmp$abs2_purity_WGS<-as.numeric(ov.pur.ploid.tmp$abs2_manual_review_purity)
}
ov.pur.ploid.tmp<-ov.pur.ploid.tmp[!duplicated(ov.pur.ploid.tmp$tumor_submitter_id)]
ov.pur.ploid<-rbind(ov.pur.ploid,ov.pur.ploid.tmp,fill=TRUE)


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

arm.dist.nocent<-arm.dist[!arm.dist$chr_arm%in%c("13p","14p","15p",
                                                 "21p","22p","PAR1","PAR2"
),]

dat.mat.a<-tidyr::pivot_wider(arm.dist.nocent[
  arm.dist.nocent$haplotype%in%c("A")&
    !grepl("X",arm.dist.nocent$chr_arm)],
  names_from = chr_arm,values_from = haplotype_mean)

dat.mat.b<-tidyr::pivot_wider(arm.dist.nocent[
  arm.dist.nocent$haplotype%in%c("B")&
    !grepl("X",arm.dist.nocent$chr_arm)],
  names_from = chr_arm, values_from = haplotype_mean)

min.mat<-pmin(data.matrix(dat.mat.a[,4:(ncol(dat.mat.a)-2)]),
              data.matrix(dat.mat.b[,4:(ncol(dat.mat.a)-2)]))
max.mat<-pmax(data.matrix(dat.mat.a[,4:(ncol(dat.mat.a)-2)]),
              data.matrix(dat.mat.b[,4:(ncol(dat.mat.a)-2)]))

dat.mat.a[,4:(ncol(dat.mat.a)-2)]<-max.mat
dat.mat.b[,4:(ncol(dat.mat.b)-2)]<-min.mat

dat.mat.X<-tidyr::pivot_wider(arm.dist.nocent[
  arm.dist.nocent$haplotype%in%c("A")&
    grepl("X",arm.dist.nocent$chr_arm)],
  names_from = chr_arm, values_from = haplotype_mean)

dat.mat.a<-dat.mat.a[dat.mat.a$sample_id%in%dat.mat.X$sample_id,]
dat.mat.b<-dat.mat.b[dat.mat.b$sample_id%in%dat.mat.X$sample_id,]

auto.medians<-matrixStats::rowMedians(data.matrix(cbind(dat.mat.a[,4:(ncol(dat.mat.a)-2)],
                                                        dat.mat.b[,4:(ncol(dat.mat.b)-2)])),na.rm=TRUE)
auto.medians.all<-matrixStats::rowMedians(data.matrix(dat.mat.a[,4:(ncol(dat.mat.a)-2)]+
                                                        dat.mat.b[,4:(ncol(dat.mat.b)-2)]),na.rm=TRUE)

# ov.pur.ploid<-fread(glue(
#   "/czdata/mleventh/TCGA_terra_metadata/{cohort}_absolute.tsv"))
participants<-dir("TCGA_terra_metadata/",pattern="participant.tsv")
participant.tables<-data.table()

for(i in 1:length(participants)){
  tmp.part<-fread(paste0("TCGA_terra_metadata/",participants[i]))
  participant.tables<-rbind(tmp.part,participant.tables,
                            fill=TRUE)
}

sex.rows<-rep("female",nrow(dat.mat.a))
sex.rows[gsub("-[0-9A-Z]+$","",dat.mat.a$sample_id)%in%
           participant.tables$submitter_id[
             participant.tables$gender%in%c("male")]]<-"male"

## repeat, plotting only female
dat.mat.a.fem<-dat.mat.a[gsub("-[0-9A-Z]+$","",dat.mat.a$sample_id)%in%
                           participant.tables$submitter_id[
                             participant.tables$gender%in%c("female")],]

female.count<-as.data.table(dat.mat.a.fem)[,.N,by=c("cohort")]

autosome.order<-c("1p","1q","2p","2q","3p","3q","4p","4q","5p","5q",
                  "6p","6q","7p","7q","8p","8q","9p","9q",
                  "10p","10q","11p","11q","12p","12q","13q","14q","15q",
                  "16p","16q","17p","17q","18p","18q","19p","19q",
                  "20p","20q","21q","22q")
## hierarchcically cluster by X chromosome
auto.medians<-matrixStats::rowMedians(data.matrix(cbind(dat.mat.a.fem[,4:(ncol(dat.mat.a)-2)],
                                                        dat.mat.b[dat.mat.b$sample_id%in%
                                                                    dat.mat.a.fem$sample_id,4:(ncol(dat.mat.b)-2)])),na.rm=TRUE)
auto.medians.combine<-matrixStats::rowMedians(data.matrix(dat.mat.a.fem[,4:(ncol(dat.mat.a)-2)]+
                                                            dat.mat.b[dat.mat.b$sample_id%in%
                                                                        dat.mat.a.fem$sample_id,4:(ncol(dat.mat.b)-2)]),na.rm=TRUE)
auto.stdev<-apply(data.matrix(dat.mat.a.fem[,4:(ncol(dat.mat.a)-2)]+
                                dat.mat.b[dat.mat.b$sample_id%in%
                                            dat.mat.a.fem$sample_id,4:(ncol(dat.mat.b)-2)]),1,stats::mad,
                  na.rm=TRUE)
auto.hap.stdev<-apply(data.matrix(cbind(dat.mat.a.fem[,4:(ncol(dat.mat.a)-2)],
                                        dat.mat.b[dat.mat.b$sample_id%in%
                                                    dat.mat.a.fem$sample_id,4:(ncol(dat.mat.b)-2)])),1,stats::mad,
                      na.rm=TRUE)

## bring in the allele fractions
in.mat.a<-fread(glue("/czlab/mleventh/TCGA_phase/{cohort}/AS_CN_analyze/review/Xa_allele_frac.txt"))
in.mat.b<-fread(glue("/czlab/mleventh/TCGA_phase/{cohort}/AS_CN_analyze/review/Xi_allele_frac.txt"))

## bring in mutations
patterns <- c("OV", sub.genes,"Hugo_Symbol")
regex_pattern <- paste(patterns, collapse = "|")

# Read only matching rows
snvs<-fread(paste0("TCGA_mutation_sigs/sig-pcawg-intersect-20260730/",
                   cohort,"_annotated_maf.txt"))

snvs.ov<-snvs[snvs$cohort_id%in%c("OV")&
                !snvs$Is_microsatellite]

variant.hierarchy<-c("Frame_Shift_Ins","Frame_Shift_Del","Splice_Site",
                     "Nonsense_Mutation","In_Frame_Del","In_Frame_Ins",
                     "START_CODON_INS","START_CODON_SNP","DE_NOVO_START_OUT_FRAME",
                     "Nonstop_Mutation",
                     "Missense_Mutation","RNA","3'UTR",
                     "5'UTR","5'Flank","Intron","IGR","Silent",
                     "COULD_NOT_DETERMINE")
variant.cols<-c("Frame_Shift_Ins"="#ef8838","Frame_Shift_Del"="#ef8838",
                "Frame Shift"="#ef8838",
                "Splice_Site"="#924da1","Nonsense_Mutation"="#861f18",
                "In_Frame_Del"="#fdf962","In_Frame_Ins"="#fdf962",
                "In Frame Indel"="#fdf962",
                "START_CODON_INS"="#985c35","START_CODON_SNP"="#985c35",
                "DE_NOVO_START_OUT_FRAME"="#ef8838",
                "Nonstop_Mutation"="#ef8838",
                "Missense_Mutation"="#3c608d",
                "RNA"="#c9554d","3'UTR"="#1e1b6a","5'UTR"="#718936",
                "5'Flank"="#ab762e","Intron"="#5dc871",
                "IGR"="#5dc871","Silent"="#6aab54",
                "COULD_NOT_DETERMINE"="#6aab54")

heat.mat<-matrix(nrow=0,ncol=length(unique(dat.mat.a.fem$sample_id)))
for(i in 1:length(sub.genes)){
  interval<-gencode[gencode$gene_name%in%c(sub.genes[i])&gencode$V3%in%c("gene"),
                    c("chr","start","end")]
  
  interval$chr<-gsub("chr","",interval$chr)
  
  cn.interval.xi<-determine_anchor_overlap(in.mat.b,interval)
  cn.interval.xa<-determine_anchor_overlap(in.mat.a,interval)
  
  
  CN.xi<-in.mat.b[unique(cn.interval.xi$rep1_idx),]
  CN.xa<-in.mat.a[unique(cn.interval.xa$rep1_idx),]
  
  CN.xi.match<-CN.xi[,match(dat.mat.a.fem$sample_id,colnames(in.mat.b)),
                     with=FALSE]
  xi.medians<-matrixStats::colMedians(data.matrix(CN.xi.match),na.rm=TRUE)
  
  CN.xa.match<-CN.xa[,match(dat.mat.a.fem$sample_id,colnames(in.mat.a)),
                     with=FALSE]
  xa.medians<-matrixStats::colMedians(data.matrix(CN.xa.match),na.rm=TRUE)
  
  xi.vec<-rep("No Change",length(xi.medians))
  xi.vec[round(xi.medians)>round(auto.medians+auto.hap.stdev)]<-"Gain"
  xi.vec[round(xi.medians)<round(auto.medians-auto.hap.stdev)]<-"Loss"
  xi.vec[round(xi.medians)<round(auto.medians-auto.hap.stdev)&
           round(xi.medians)<=0]<-"Deletion"
  
  xa.vec<-rep("No Change",length(xa.medians))
  xa.vec[round(xa.medians)>round(auto.medians+auto.hap.stdev)]<-"Gain"
  xa.vec[round(xa.medians)<round(auto.medians-auto.hap.stdev)]<-"Loss"
  # xa.vec[round(xa.medians)<round(auto.medians-auto.hap.stdev)&
  #          round(xa.medians)<=0]<-"Deletion"
  
  mut.sub<-snvs.ov[snvs.ov$Hugo_Symbol%in%sub.genes[i]]
  
  my_order_index <- order(factor(mut.sub$Variant_Classification, 
                                 levels = variant.hierarchy, ordered = TRUE))
  
  mut.sub.sort<-mut.sub[my_order_index,]
  mut.vec<-rep("No Change",length(xi.medians))
  
  for(varclass in unique(mut.sub$Variant_Classification)){
    mut.vec[colnames(CN.xa.match)%in%mut.sub$Tumor_Sample_Barcode[
      mut.sub$Variant_Classification%in%c(varclass)]]<-varclass
  }
  
  res.mat<-rbind(xi.vec,
                 xa.vec,
                 mut.vec)
  
  rownames(res.mat)<-c(paste0(sub.genes[i]," Xi CN"),
                       paste0(sub.genes[i]," Xa CN"),paste0(sub.genes[i]," mutation"))
  colnames(res.mat)<-colnames(CN.xa.match)
  
  heat.mat<-rbind(heat.mat,res.mat)
}

write.table(heat.mat,"/czlab/mleventh/X_chrom_deseq/exclusivity_heatmap.txt",
            sep='\t',quote=F,row.names=F)
heat.mat<-gsub("_"," ",heat.mat)
heat.mat[heat.mat=="Frame Shift Ins"|heat.mat=="Frame Shift Del"]<-"Frame Shift"
custom_colors <- c("No Change" = "lightgrey", "Deletion" = "blue", "Loss"="lightblue",
                   "Gain"="red","Intron"="#5dc871","Missense Mutation"="#3c608d",
                   "3'UTR"="#1e1b6a","Frame Shift"="#ef8838",
                   "Silent"="#6aab54","5'Flank"="#ab762e","In Frame Del"="#fdf962",
                   "5'UTR"="#718936")


heat.mat.order<-heat.mat[#c(1,4,7,2,5,8,3,6,9),
  ,order(heat.mat[1,],heat.mat[4,],heat.mat[7,])]
#heat.mat.test<-gsub("\"","",heat.mat)
row.height<-0.2

condition.rows<-data.frame(factor(c(rep("KDM6A",3),rep("KDM5C",3),
                                    rep("DDX3X",3)),levels=c("KDM6A","KDM5C","DDX3X")))
rownames(heat.mat.order)<-gsub("KDM5C |KDM6A |DDX3X ","",rownames(heat.mat.order))

pdf("/czlab/mleventh/TCGA_phase/X_chrom_deseq/plots/OV_Xi_loss_Xa_exclusivity_difforder_rename.pdf",
    width=6.9384,height=2.229167)
p1<-Heatmap(heat.mat.order,
            name="Alteration",
            #row_title = NULL,
            height=unit(1,"in"),
            row_gap = unit(1, "mm"),
            cluster_row_slices=FALSE,
            row_names_side="left",
            row_split=condition.rows,
            row_title_rot = 0,  
            row_title_gp = gpar(fontsize = 6),
            heatmap_legend_param = list(
              labels_gp = gpar(fontsize = 6),
              title_gp = gpar(fontsize = 6),
              ncol=2
            ),
            row_names_gp = gpar(fontsize = 6),
            column_names_gp = gpar(fontsize = 6),
            show_column_dend = FALSE,
            #breaks=breaks,
            #color=cols,
            #col=col_fun,
            col=custom_colors,
            show_row_names = TRUE,
            show_column_names=FALSE,
            column_names_rot = 60,
            cluster_columns = FALSE,
            cluster_rows=FALSE,
            use_raster=TRUE,raster_quality = 5
            #raster_by_magick=TRUE
)

draw(p1)
dev.off()