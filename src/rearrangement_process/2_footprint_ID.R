library(data.table)
library(ggplot2)
library(glue)
library(optparse)
library(igraph)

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

calc_adjacency<-function(df,group,n=1){
  ## calculate distance between breakpoints, head-to-tail, 
  ## head-to-head, tail-to-tail, and tail-to-head
  
  ##df: input dataframe
  ##group: category to group the observations in (i.e. cluster vs patient)
  ##n: set shift, n=2 for all adjacent bps, n=1 for insertions
  
  df<-df[order(df[["chr"]],df[["start"]],df[["end"]]),]
  
  df[ , diff_start := start - data.table::shift(start,n=n), by = group] 
  # df[ , diff_end := end - shift(end,n=n), by = group] 
  # df[ , head_tail := start - shift(end,n=n), by = group] 
  # df[ , tail_head := end - shift(start,n=n), by = group] 
  
  df[ , diff_start_rev := start - data.table::shift(start,n=-n), by = group] 
  # df[ , diff_end_rev := end - shift(end,type="lead"), by = group] 
  # df[ , head_tail_rev := start - shift(end,type="lead"), by = group] 
  # df[ , tail_head_rev := end - shift(start,type="lead"), by = group] 
  
  return(df)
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
                default='BRCA'))))

cohort<-option_list$cohort

chr.arms<-fread("/czdata/References/GRCh38/ChrArms.txt")

cohort.list<-c("ACC",
                 "BLCA","LGG","BRCA","CESC","CHOL","CRC","ESCA","GBM",
                                "HNSC","KICH","KIRC","KIRP","LIHC","LUAD","LUSC","DLBC","MESO",
                                "OV","PAAD","PCPG","SARC","SKCM","PRAD",
                                "STAD","TGCT","THYM","THCA","UCS","UCEC","UVM")
}
for(cohort in cohort.list){
  print(cohort)
  adj.cut<-2e4
  if(mode%in%c("TCGA")){
    prad.sv<-fread(paste0("Filtered_SV_tsv_111026/manta_rescue/",
                          cohort,"_breakpoints_manta_rescue.txt"))
  }else{
    tmp.sv<-fread(paste0("radiation_breakpoints/",cohort,".txt"),
                  col.names=c("sample","chr","pos","orientation",
                              "chr_rearrange","pos_rearrange",
                              "orientation_rearrange", "class","comments"))
    tmp.sv$pos<-as.numeric(tmp.sv$pos)
    tmp.sv$pos_rearrange<-as.numeric(tmp.sv$pos_rearrange)
    tmp.sv$orientation<-gsub("\\)|\\(","",tmp.sv$orientation)
    tmp.sv$orientation_rearrange<-gsub("\\)|\\(","",tmp.sv$orientation_rearrange)
    tmp.sv$individual<-gsub(", [0-9]+x","",tmp.sv$sample)
    tmp.sv$str<-0
    tmp.sv$str[which(tmp.sv$orientation=="+")]<-1
    tmp.sv$str_rearrange<-0
    tmp.sv$str_rearrange[tmp.sv$orientation_rearrange=="+"]<-1
    
    tmp.sv1<-tmp.sv[tmp.sv[["chr_rearrange"]]!=""&
                      !tmp.sv$chr%in%c("?")&
                      !tmp.sv$chr_rearrange%in%c("?"),
                    c("individual","chr","pos","str","chr_rearrange",
                      "pos_rearrange","str_rearrange","class","comments"),with=FALSE]
    tmp.sv2<-tmp.sv[tmp.sv[["chr_rearrange"]]!=""&
                      !tmp.sv$chr%in%c("?")&
                      !tmp.sv$chr_rearrange%in%c("?"),
                    c("individual","chr_rearrange","pos_rearrange",
                      "str_rearrange","chr","pos","str","class","comments"),with=FALSE]
    colnames(tmp.sv2)[2:7]<-c("chr","pos","str","chr_rearrange","pos_rearrange",
                              "str_rearrange")

    prad.sv<-rbind(tmp.sv1,tmp.sv2)
    prad.sv$start<-prad.sv$pos
    prad.sv$end<-prad.sv$pos
    
    prad.sv<-prad.sv[!is.na(prad.sv$pos)]
    
    prad.sv$span<-NA
    prad.sv$span[
      prad.sv$chr==prad.sv$chr_rearrange]<-abs(prad.sv$pos[
        prad.sv$chr==prad.sv$chr_rearrange]-prad.sv$pos_rearrange[
          prad.sv$chr==prad.sv$chr_rearrange])
    
    prad.sv<-prad.sv[!(prad.sv$pos==prad.sv$pos_rearrange&prad.sv$str==prad.sv$str_rearrange),]
    
    prad.sv<-prad.sv[!duplicated(prad.sv[,c("chr","pos","str","chr_rearrange","pos_rearrange","str_rearrange")])]
  }
  
  prelim.dist<-calc_adjacency(prad.sv,group=c("chr","individual"))
  prelim.dist$distance<-abs(prelim.dist$diff_start_rev)
  
  prelim.dist[,"str_partner":=data.table::shift(str,n=1),by=c("individual","chr")]
  prelim.dist[,"str_partner_rev":=data.table::shift(str,n=-1),by=c("individual","chr")]
  prelim.dist$str_partner_rev[is.na(prelim.dist$str_partner_rev)]<-"x"
  
  prelim.dist[,"chr_partner":=data.table::shift(as.character(chr),n=-1),by=c("individual","chr")]
  prelim.dist[,"start_partner":=data.table::shift(start,n=-1),by=c("individual","chr")]
  
  short.insertions<-prelim.dist[(prelim.dist$str==1&prelim.dist$str_partner_rev==0&
                                   prelim.dist$distance<=adj.cut)|(
    prelim.dist$str==1&prelim.dist$str_rearrange==0&prelim.dist$span<=adj.cut)]
  insertion.remove.recip<-prelim.dist[!((prelim.dist$individual%in%short.insertions$individual&
                                           prelim.dist$start%in%short.insertions$start&
                                           prelim.dist$chr%in%short.insertions$chr)|
                                          (prelim.dist$individual%in%short.insertions$individual&
                                             prelim.dist$start%in%short.insertions$pos_rearrange&
                                             prelim.dist$chr%in%short.insertions$chr_rearrange))]
  
  second.dist<-prelim.dist
  adj.bps<-second.dist[second.dist$distance<=adj.cut,]
  adj.bps$dict<-paste0(adj.bps$individual,":",adj.bps$chr,":",adj.bps$start)
  
  second.dist$dict<-paste0(second.dist$individual,":",second.dist$chr,":",second.dist$start)
  
  ## build node and edgelist, make an edge if distance is within cutoff, collapse footprints
  footprint.dt<-data.table()
  for(pat in unique(second.dist$individual)){
    print(pat)
    candidate<-second.dist[second.dist$individual%in%c(pat),]
    edgelist.df<-data.table()
    cplex.count<-1
    for(i in 1:nrow(candidate)){
      node1<-candidate[i,]
      
      ## build edge if there is adjacency
      
      if(node1$distance<=adj.cut&!is.na(node1$distance)){
        adj.edge<-data.table(from=i,to=i+1)
        edgelist.df<-rbind(edgelist.df,adj.edge)
      }else{
        adj.edge<-data.table(from=i,to=i)
        edgelist.df<-rbind(edgelist.df,adj.edge)
      }
    }
    egraph<-graph_from_data_frame(edgelist.df,directed=FALSE)
    comp <- components(egraph,mode="strong")
    
    membership.df <- data.table(
      name = names(comp$membership),
      Component = comp$membership)
    
    # Annotate all rows in the original dataframe
    
    candidate$component<-membership.df$Component
    
    candidate[,"footprint":=paste0(paste0(str,collapse="_"),":",component),
              by=c("component")]
    
    candidate[,`:=`(footprint_min=min(pos),
                footprint_max=max(pos)),
                         by=c("component")]
    
    footprint.dt<-rbind(footprint.dt,candidate)
  }
  
  dir.create("Filtered_SV_tsv_111026/footprint_anno/")
  dir.create("Filtered_SV_tsv_111026/footprint_anno/permissive/")
  write.table(footprint.dt,paste0(
    "Filtered_SV_tsv_111026/footprint_anno/permissive/",
                    cohort,"_footprints.txt"),sep='\t',quote=F,row.names=F)
  
}
