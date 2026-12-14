library(data.table)
library(ggplot2)
library(karyoploteR)
library(glue)

## plot a key example
phase<-fread(glue("/czlab/mleventh/TCGA_phase/OV/RNA_correct_phase/DNA_CN/review/TCGA-13-2060-01A_RNA_phase.txt"))
phase$chr<-paste0("chr",phase$chr)

phase$A_corr[phase$A_corr<0]<-0
phase$B_corr[phase$B_corr<0]<-0
#phase<-phase[phase$A_corr>=0&phase$B_corr>=0]

rna.vals<-fread(glue("/czlab/mleventh/TCGA_phase/OV/RNA_correct_phase/RNA_AF/review/TCGA-13-2060-01A_RNA_rephase.txt"))
rna.vals$chr<-rna.vals$contig
#rna.vals$start<

rna.ranges<-GenomicRanges::makeGRangesFromDataFrame(rna.vals,
                                                    keep.extra.columns = TRUE)

# pdf(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/plots/TCGA-13-2060-01A_example_stretch.pdf"),
#     width=2.7071,height=3.9939)
pdf(paste0("/czlab/mleventh/TCGA_phase/X_chrom_deseq/plots/TCGA-13-2060-01A_example_normal.pdf"),
    width=4.00974,height=2)
pp <- getDefaultPlotParams(plot.type=4)
pp$rightmargin <- 0.13
pp$data1inmargin <- 2
kp<-plotKaryotype(genome="hg38",chromosomes=c("chrX"),
                  plot.type=4,plot.params=pp,
                  labels.plotter=NULL
)

#kpAxis(kp, r=0,r1=0.45)

kpPoints(kp, data=phase, chr=c("chrX"),x=phase$start,
         y=phase$B_corr, cex=0.3, r0=0.45, r1=1,
         ymin=0,ymax=ceiling(max(phase$A_corr,na.rm=TRUE)),#ymax=2, ymin=-3, 
         col="black")

kpPoints(kp, data=phase, chr=c("chrX"),x=phase$start,
         y=phase$A_corr, cex=0.3, r0=0.45, r1=1,
         ymin=0,ymax=ceiling(max(phase$A_corr,na.rm=TRUE)),#ymax=2, ymin=-3, 
         col="grey")

kpAxis(kp, tick.pos = seq(0,max(c(phase$A_corr,
                                  phase$B_corr),na.rm=TRUE),by=2), r0=0.45, r1=1, ymax=max(c(phase$A_corr,
                                                                                             phase$B_corr),na.rm=TRUE), ymin=0,
       cex=0.5)
# kpAddLabels(kp, labels = c("Haplo"), 
#             srt=90, pos=1, label.margin=0.04)

kpPoints(kp, data=rna.ranges, chr=c("chrX"),x=rna.ranges$start,
         y=rna.ranges$A, cex=0.3, r0=0, r1=0.35, 
         ymin=0,ymax=1,#ymax=2, ymin=-3, 
         col="grey")

kpPoints(kp, data=rna.ranges, chr=c("chrX"),x=rna.ranges$start,
         y=rna.ranges$B, cex=0.3, r0=0, r1=0.35, 
         ymin=0,ymax=1,#ymax=2, ymin=-3, 
         col="black")
kpAxis(kp, tick.pos = c(0,0.5,1), r0=0, r1=0.35, ymax=1, ymin=0,
       cex=0.5)
# kpAddLabels(kp, labels = c("Position MB"), 
#             srt=90, pos=1, label.margin=0.04)
kpAddBaseNumbers(kp, tick.dist = 10e6,tick.len = 1.5,
                 tick.col = "white",cex = 0.5,minor.tick.len = 0)

# legend(x="topright", legend=c("Xi","Xa"), 
#        fill=c("grey","black"), bty="n",cex=0.5)
dev.off()



