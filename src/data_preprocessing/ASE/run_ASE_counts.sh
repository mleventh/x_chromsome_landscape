#!/bin/bash
#SBATCH -c 2
#SBATCH --mem=10G
#SBATCH -o /homes6/mleventh/stdouts/ASE_%j.out
#SBATCH -e /homes6/mleventh/stderr/ASE_%j.err
#Step 7: Collect Allelic Counts

# prefix for argument 1 is the path to the merged VCF
## argument 2: input bam
## argument 3: path to ASE output
## argument 4: path to read group renamed bam

set -euxo pipefail

for chr in {22..1} X; do

		echo "remove indels and multiallelic sites"

		/czlab/Software/GATK/gatk-4.2.4.1/gatk SelectVariants \
			-V $1_chr${chr}.AllelicReadCounts_1kGP.vcf.gz \
			-O $3/tmpdir/snp_only/$4.vcf.gz \
			--restrict-alleles-to BIALLELIC \
			--select-type-to-include SNP

        echo "rehead"
        
        #bcftools reheader $1_chr${chr}.AllelicReadCounts_1kGP.vcf.gz --samples $4 $5 | bcftools norm --rm-dup all | bgzip > $3/tmpdir/$4.vcf.gz
		bcftools reheader $3/tmpdir/snp_only/$4.vcf.gz --samples $4 $5 | bcftools norm --rm-dup all | bgzip > $3/tmpdir/$4.vcf.gz

        echo "index"
        tabix -p vcf -f $3/tmpdir/$4.vcf.gz
        
        echo "readcount"
        /czlab/Software/GATK/gatk-4.2.4.1/gatk --java-options -Xmx8000m ASEReadCounter \
		-R /czlab/References/GRCh38/Homo_sapiens_assembly38.fasta \
		-V $3/tmpdir/$4.vcf.gz \
		--lenient --seconds-between-progress-updates 100 -L chr${chr} \
		-I $2 -O $3/$4.RNA.chr${chr}.hetSNP.AD.txt

    
done