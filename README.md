Code for re-creating the analyses and figures from Leventhal et al. The genomic landscape of the active and the inactive X chromosome in cancer.

As shorthand, Xa refers to the active X chromosome and Xi refers to the transcriptionally inactive X chromosome.

The src directory has subdirectories based on the tasks performed:

```data_preprocessing``` should be run first, which preprocesses TCGA or CCLE data and performs the whole chromosome haplotype phasing using WGS and RNA

All other scripts can be run in parallel, except for ```figure_code``` which should be run last:

```snv_processing```: calculating mutations per megabase on the X chromosome, autosomal disomies and autosomal monosomies. Needed for figure 5 and supplementary figures 7 and 8

```rearrangement_process```: Processing somatic rearrangements to phase breakpoints and classify copy number changepoints as clonal and subclonal. Needed for figure 6 and supplementary figures 9 and 10

```gistic```: Preprocessing scripts to analyze recurrent copy number alterations on Xa and Xi with GISTIC. Needed for supplementary figure 6.

```differential_expression```: Scripts for running differential expression analysis relative to linear changes in Xa and Xi copy number. Needed for figures 3, and 4 

```dependency_calling```: Scripts for identifying differential dependencies. Needed for supplementary figures 3 and 6
