import numpy as np, os, sys, re, subprocess

def main():
    in_bam=sys.argv[1]
    in_vcf=sys.argv[2]
    out_name=sys.argv[3]
    
    ### change read groups of BAMs ASEReadCounter runs properly

    rg_line=subprocess.check_output(f'samtools view -H {in_bam} | grep \"^@RG\"',
                        shell=True).decode('utf-8').split('\t')

    sample=re.search(r'TCGA-[0-9A-Z]+-[0-9A-Z]+-[0-9A-Z]+',rg_line[2]).group(0)
    rg_id=re.sub(r'SM:|\n','',rg_line[2])
    
    os.system(f'sbatch ../ASE/run_ASE_counts.sh {in_vcf} {in_bam} {out_name} {sample} {rg_id}')
		
if __name__=='__main__':
	main()