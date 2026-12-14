import pandas as pd,numpy as np
import os, sys
import re
import subprocess

## merge heterozygous sites into per-chromosome VCFs for EAGLE2 phasing
## the TSVs also need to be converted to VCF format
def main():
    in_dir=sys.argv[1]
    chrom=sys.argv[2]

    files=os.listdir(f'{in_dir}/allelic_counts/')
    
    basenames=[re.sub(r'_AllelicReadCounts_1kGP\.tsv\.gz','',filelist[i]) for i in np.arange(len(filelist))]
    print(basenames)
    print(chrom)
    iterate=0
    for i in np.arange(len(filelist)):
        in_tsv=pd.read_csv(f'{in_dir}/allelic_counts/{filelist[i]}',sep='\t',
                          compression="gzip")

        sub_tsv=in_tsv[in_tsv['contig'].isin([chrom])]

        #if len(in_tsv.index)>0:
        if len(sub_tsv.index)>0:
            vcf_df=pd.DataFrame({'#CHROM':sub_tsv['contig'],'POS':sub_tsv['position'],
                            'ID':sub_tsv['variantID'],'REF':sub_tsv['refAllele'],
                            'ALT':sub_tsv['altAllele'],'QUAL':'.',
                            'FILTER':'PASS','INFO':'.','FORMAT':'GT',
                            f'{basenames[i]}':'0/1'})
        else:
            vcf_df=pd.DataFrame({'#CHROM':chrom,'POS':'.',
                            'ID':'.','REF':'.',
                            'ALT':'.','QUAL':'.',
                            'FILTER':'PASS','INFO':'.','FORMAT':'GT',
                            f'{basenames[i]}':'0/1'},index=[0])

        if i==0:
            merged_df=vcf_df
        else:
            merged_df=pd.merge(merged_df,vcf_df,on=['#CHROM','POS','ID','REF','ALT','QUAL',
                                               'FILTER','INFO','FORMAT'],how='outer')
            merged_df=merged_df.fillna('.')
            merged_df.loc[merged_df[f'{basenames[i]}'].isin(['.']),f'{basenames[i]}']='./.'
            

    merged_sorted=merged_df.sort_values(by=['POS'])
    
    os.makedirs(f'{in_dir}/allelic_counts/vcf', exist_ok=True)
    with open(f'{in_dir}/allelic_counts/vcf/{in_dir}_{chrom}.AllelicReadCounts_1kGP.vcf','a') as f:
        f.write('##fileformat=VCFv4.2\n')
        f.write('##reference=GRCh38\n')
        f.write('##source=dbSNP\n')
        f.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        f.write('##GT=<Description="Genotype, all heterozygous">\n')
        f.write('##contig=<ID=chr1,length=248956422>\n')
        f.write('##contig=<ID=chr2,length=242193529>\n')
        f.write('##contig=<ID=chr3,length=198295559>\n')
        f.write('##contig=<ID=chr4,length=190214555>\n')
        f.write('##contig=<ID=chr5,length=181538259>\n')
        f.write('##contig=<ID=chr6,length=170805979>\n')
        f.write('##contig=<ID=chr7,length=159345973>\n')
        f.write('##contig=<ID=chr8,length=145138636>\n')
        f.write('##contig=<ID=chr9,length=138394717>\n')
        f.write('##contig=<ID=chr10,length=133797422>\n')
        f.write('##contig=<ID=chr11,length=135086622>\n')
        f.write('##contig=<ID=chr12,length=133275309>\n')
        f.write('##contig=<ID=chr13,length=114364328>\n')
        f.write('##contig=<ID=chr14,length=107043718>\n')
        f.write('##contig=<ID=chr15,length=101991189>\n')
        f.write('##contig=<ID=chr16,length=90338345>\n')
        f.write('##contig=<ID=chr17,length=83257441>\n')
        f.write('##contig=<ID=chr18,length=80373285>\n')
        f.write('##contig=<ID=chr19,length=58617616>\n')
        f.write('##contig=<ID=chr20,length=64444167>\n')
        f.write('##contig=<ID=chr21,length=46709983>\n')
        f.write('##contig=<ID=chr22,length=50818468>\n')
        f.write('##contig=<ID=chrX,length=156040895>\n')
        f.write('##contig=<ID=chrY,length=57227415>\n')
        f.write('##contig=<ID=chrM,length=16569>\n')
            
        merged_sorted.to_csv(f,index=False,sep='\t')

if __name__=='__main__':
    main()
    
        