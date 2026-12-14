#!/bin/bash
#SBATCH -n 12 #Number of cores requested
#SBATCH -J Eagle
#SBATCH -N 1 #Ensure all cores are one machine
#SBATCH --mem=256G #Memory in GB (see also --mem-per-cpu)
#SBATCH -o stdouts/eagle_output_%j.out #Standard out goes here
#SBATCH -e stderr/eagle_error_%j.err #Standard err goes here

## ensure target vcfs are gzipped and indexed
## $1 is the file prefix for the merged VCF, including input directory up to chromosome number
## $2 is chromosome number
## $3 is the output directory

for f in $1*.vcf; do bgzip $f;done
for f in $1*.vcf.gz; do tabix -p vcf -f $f;done
Eagle_v2.4.1/eagle --vcfTarget="$1_chr$2.AllelicReadCounts_1kGP.vcf.gz" --vcfRef="references/GRCh38/resources/chr$2.1000G.genotypes.bcf" --geneticMapFile="Eagle_v2.4.1/tables/genetic_map_hg38_withX.txt.gz" --chrom=$2 --outPrefix=$3_$2 --numThreads=12
