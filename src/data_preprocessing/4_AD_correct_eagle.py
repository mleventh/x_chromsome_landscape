import numpy as np, pandas as pd, matplotlib.pyplot as plt
from scipy import stats
import matplotlib as mpl
import scipy
import glob
import os,re
from matplotlib.backends.backend_pdf import PdfPages
import sys, h5py
import warnings

ord_chr=['1','2','3','4','5','6','7','8','9','10',
            '11','12','13','14','15','16','17','18','19','20','21','22','X']

color_lookup = {
    'gneg': (1., 1., 1.),
    'gpos25': (0.75,0.75,0.75),
    'gpos50': (0.5,0.5,0.5),
    'gpos75': (0.25,0.25,0.25),
    'gpos100': (0., 0., 0.),
    'acen': (.9,0.,0.),
    'gvar': (0.5,0.25,0),
    'stalk': (.9, .9, .9),
    }

def read_cytobands(cytoband_file, chrs):
   cytobands_all = pd.read_csv(cytoband_file, sep = '\t')
   cytobands = cytobands_all[cytobands_all['chr'].isin(["chr" + i for i in chrs])] #select for chromosomes of interest
   return cytobands, cytobands_all


def size_dots(copy_number_data):
  num_dots = copy_number_data.shape[0]
  if num_dots < 500:
    return 10
  if num_dots < 1000:
    return 5
  else:
    return 1

# def get_displacement(chr_sizes, chr):
#   return chr_sizes.loc[:chr,].sum() - chr_sizes.loc[chr]

def dis_map(copy_number_data):
  # chr_sizes = copy_number_data.groupby('CONTIG')['END'].max().reindex(ord_chr, level='CONTIG', fill_value=0)
  unordered_chr = [i for i in copy_number_data['contig'].unique() if i not in [str(i) for i in ord_chr]]
  chr_sizes = copy_number_data.groupby('contig')['end'].max().reindex([str(i) for i in ord_chr] + unordered_chr, level='contig',
                                                                      fill_value=0)
  displacement = {}
  for i in chr_sizes.index:
    if i not in displacement.keys():
      displacement[i] = sum(chr_sizes[:i]) - chr_sizes[i]
  return displacement

def plot_cn(cn, cytoband, sample=None, segments=None):
  cn = cn.copy()
  cytoband = cytoband.copy()
  cytoband['chr'] = cytoband['chr'].str.replace('chr', '', regex=False)
  cytoband = cytoband[cytoband['chr'].isin(cn['contig'].unique())] #will only plot cytobands for chr in cn data if there is cytoband available 
  # genome_size = cytoband.groupby('chr')['end'].max().sum()
 
  unordered_chr = [i for i in cn['contig'].unique() if i not in [str(i) for i in ord_chr]]
  chr_sizes = cn.groupby('contig')['end'].max().reindex([str(i) for i in ord_chr]+unordered_chr, level='contig', fill_value=0)
  displacement_map = dis_map(cn)
  dot_size = size_dots(cn)
  
  title = cn['contig'].iloc[0] #default for one chromosome
  
  if sample != None: #if sample is given, include in title 
    title = sample + ' ' + cn['contig'].iloc[0]

  ymax = max(cn[['A', 'B']].max())
  yticks = [0] + [2**i for i in range(int(np.log2(ymax) + 1) + 1)] #+1 to get the next 2^x above the max val and +1 to make range inclusive 
  xticks = [i for i in range(0, np.max(cytoband['end']), 10000000)] #every 10mb
  xtick_labels = [str(int(i/1000000)) for i in range(0, np.max(cytoband['end']), 10000000)] #every 10mb but labeled by 1mb multiples (10 mb is 10, 20 is 20 etc)
  cn['displacement'] = cn['contig'].map(displacement_map)
  cytoband['displacement'] = cytoband['chr'].map(displacement_map)
  xmax = cytoband["end"].max() #the size of the chromosome
  border = 'black' #edgecolor for the plots
  labelsize='xx-large'

  #if more than 1 chromosome, set labels/dot size/other params accordingly 
  if cn['contig'].nunique() > 1:
    title = "Whole Genome"
    if sample != None:
       title= sample + " Whole Genome"
    xtick_labels = cn['contig'].unique() 
    ##the middle (start - end /2) of each chromosome + displacement (size of other chomosomes before it) --> (start-end)/2  +  displacement
    #start is always 1 before displacement and cn is ordered within the contig groups so can access 'END' through -1 indexing 
    xticks = [(1 + cn[cn['contig'] == x].iloc[-1]['end'])/2 + displacement_map[x] for x in xtick_labels]
    xtick_labels=[i for i in cn['contig'].unique()] #reset xticks
    xmax = chr_sizes.sum() #the size of all the chromosomes combined 
    border = None #edgecolor for the plots 
    labelsize='x-large'

  #initialize figure
  fig, (ax1, ax2) = plt.subplots(nrows=2,
                                  sharex=True,
                                    figsize=(15,3),
                                      gridspec_kw={'height_ratios': [4, 0.5]},
                                        constrained_layout=True)
  
  #axis parameters for both plots
  ax1.tick_params(axis='both', labelsize=labelsize)
  ax2.tick_params(axis='both', labelsize=labelsize)

  #add segment lines if provided with segment data
  if isinstance(segments, pd.DataFrame):
    #centromere = [cytoband[cytoband['stain'] == 'acen'].iloc[0]['start'] ,cytoband[cytoband['stain'] == 'acen'].iloc[-1]['end']] #range of cytoband
    ph1 = segments[segments['SAMPLE'] == 'PH1']
    ph1_coord = pd.concat([ph1, ph1.rename(columns={'start': 'x','end':'START'})], axis=0)[['START', 'CN', 'CONTIG']].sort_values(by='START')
    ph1_coord['displacement'] = ph1_coord['CONTIG'].map(displacement_map)
    ph2 = segments[segments['SAMPLE'] == 'PH2']
    ph2_coord = pd.concat([ph2, ph2.rename(columns={'start': 'x','end':'START'})], axis=0)[['START', 'CN', 'CONTIG']].sort_values(by='START') #sort values bc plots sequentially 
    ph2_coord['displacement'] = ph2_coord['contig'].map(displacement_map)
    ax1.plot(ph1_coord['START'] + ph1_coord['displacement'], ph1_coord['CN'], '-', color='red',alpha=.5)
    ax1.plot(ph2_coord['START'] + ph2_coord['displacement'], ph2_coord['CN'], '-', color='blue',alpha=.5)
  
  #CN scatter plot
  # ax1.scatter(x=cn['start'] + cn['displacement'], y=cn['A'], c="blue", s=dot_size)
  # ax1.scatter(x=cn['start'] + cn['displacement'], y=cn['B'], c="red", s=dot_size)
  ax1.scatter(x=cn['start'] + cn['displacement'], y=cn['A'], c="grey", s=dot_size)
  ax1.scatter(x=cn['start'] + cn['displacement'], y=cn['B'], c="black", s=dot_size)
  # ax1.set_xlim(0,xmax)
  ax1.grid(True, which='major', linestyle='--', axis='y', color='black')
  ax1.get_xaxis().set_visible(False)
  ax1.spines[['top', 'bottom', 'right']].set_visible(False)
  ax1.set_yscale("symlog", base=2) #make the scale of y axis log2
  ax1.set_ylim(-0.1, yticks[-1] + 0.1) #-0.1 so that bottom grid line shows
  ax1.set_yticks(yticks, yticks) #manually set the labels

  #vertical line at start of each chromosome (end of previous): 
  chr_ends = cytoband.groupby('chr')['end'].max()
  for end in chr_ends.index:
    # ax1.axvline(x=displacement_map[end.split('chr')[1]] + chr_ends[end], color='grey', alpha=0.5, ymin=0)
      ax1.axvline(x=displacement_map[end] + chr_ends[end], color='grey', alpha=0.5, ymin=0)

  #cytoband plot
  cytoband['width'] = cytoband['end'] - cytoband['start']
  cytoband['color'] = cytoband['stain'].map(color_lookup)
  ax2.barh(y=0, width=cytoband['width'], left=cytoband["start"] + cytoband['displacement'], color=cytoband['color'], edgecolor=border)
  
  #plot unordered chr with empty cytoband space
  if len(unordered_chr) > 0: 
     for uc in unordered_chr:
        ax2.barh(y=0, width=chr_sizes[uc], left=displacement_map[uc], color='white', edgecolor=None)

  ax2.set_xlim(0, xmax) #xmax = chr_sizes.sum()

  ax2.get_yaxis().set_visible(False)
  ax2.set_xticks(xticks, xtick_labels)
  #ax2.spines[['top', 'bottom', 'right', 'left']].set_visible(False)

  #ax2.set_xlim(0,30000000)

  ax1.set_title('10kb bins', fontsize=10, y=1.0)
  plt.suptitle(title)
  plt.show()
  plt.close()
  return fig

#get cn plot for a particular chromosome
def plot_by_chr(chr, cn, cyto, sample=None, seg=None, path=None):
    sub_cn = cn[cn['contig'] == chr]
    sub_cyto = cyto[cyto['chr'] == chr]
    if isinstance(seg, pd.DataFrame):
        sub_seg = seg[seg['CONTIG'] == chr]
        cn_plot = plot_cn(sub_cn, sub_cyto, sub_seg, sample)

    else: cn_plot = plot_cn(sub_cn, sub_cyto, sample)
    if path != None:
        cn_plot.savefig(path+chr+'.pdf')

#cn plots for all chrs and genome wide
def plot_all(chrs, cn, cyto, sample=None, seg=None, path=None):
    for chr in chrs:
        sub_cn = cn[cn['contig'] == chr]
        sub_cyto = cyto[cyto['chr'] == chr]
        if isinstance(seg, pd.DataFrame):
            sub_seg = seg[seg['CONTIG'] == chr]
            cn_plot = plot_cn(sub_cn, sub_cyto, sub_seg)
        else: cn_plot = plot_cn(sub_cn, sub_cyto)
        if path != None:
            cn_plot.savefig(path+chr+'.pdf')
    if path != None:
        plot_cn(cn, cyto, sample).savefig(path+'genome.pdf')
    else:
        plot_cn(cn, cyto, sample)
        
#cn plots for selected chrs
def plot_some(chrs, cn, cyto, sample=None, seg=None, path=None):
    for chr in chrs:
        sub_cn = cn[cn['contig'] == chr]
        sub_cyto = cyto[cyto['chr'] == f'chr{chr}']
        if isinstance(seg, pd.DataFrame):
            sub_seg = seg[seg['contig'] == chr]
            cn_plot = plot_cn(sub_cn, sub_cyto, sub_seg, sample)
        else: 
            cn_plot = plot_cn(sub_cn, sub_cyto, sample)
        if path != None:
            cn_plot.savefig(path+'chr'+chr+'.pdf')

#cn plot whole genome 
def plot_genome(cn, cyto, sample=None, seg=None, path=None, bin_size=None):
    if path != None:
        plot_cn(cn, cyto, sample).savefig(path+sample+'_whole_genome_CN_'+bin_size+'.pdf')
    else:
        return plot_cn(cn, cyto, sample)

## returns a dataframe of the centromeric regions of the provided chromosomes [CHROM START END]
### chrs should be list of the names of the chromosome as they are labeled in the gBands.hg38.head.text file
def centromeric_regions(chrs, cytoband_file):
    cytobands_all = pd.read_csv(cytoband_file, sep = '\t')
    cytobands = cytobands_all[(cytobands_all['chr'].isin(chrs)) & (cytobands_all['stain'] == 'acen')]
    centromeres = pd.DataFrame(columns=['CHROM','START','END'])
    for chr in chrs:
        if chr not in cytobands['chr'].unique():
            continue
        tmp = cytobands[cytobands['chr']==chr]
        start = tmp.iloc[0]['start']
        end = tmp.iloc[-1]['end']
        centromeres = pd.concat([centromeres, pd.DataFrame({'CHROM':chr, 'START':start, 'END':end},index=[centromeres.shape[0]])])
    return centromeres


## combines read count data over the current bin size to the target bin size, masks the centromeric regions
### combine bins where the start pos is within the intervals of desired length
#### due to masked regions you may end up getting intervals that do
##### not completely cover the interval or regions that go over the desired bin size 
###### you may also get bins that are shorter depending on the size of the chromosome.
####### if you have evenly spaced bins with no masked regions, every 
######## int(target_size/current_size) bin end should line up with the target end.
######### excludes bins that cross into the centromere or are in the centromere
def merge_intervals_mask_cent(target_size, intervals, cytoband_file):
    #initialize the final df
    merged=pd.DataFrame(columns=intervals.columns)

    #infer the current interval size from the given intervals
    #given intervals should be 1 indexed not 0 indexed
    current_size = intervals.loc[0,'END'] - intervals.loc[0,'START'] + 1
    print('inferred bin size is ' + str(current_size))
    
    #centromere locations
    centromeres = centromeric_regions(intervals['CONTIG'].unique(), cytoband_file)
    #split data by the chromosome
    for chr in intervals['CONTIG'].unique():
        if chr not in centromeres['CHROM'].unique():
            continue
        #location of centromere
        cent_start = centromeres[centromeres['CHROM'] == chr]['START'].iloc[0] #only one item in this slice
        cent_end = centromeres[centromeres['CHROM'] == chr]['END'].iloc[0]

        #intervals of current size in chr
        tmp = intervals[(intervals['CONTIG']==chr)&~(((intervals['START']<cent_start)&(intervals['END']>cent_end))|
                                                   ((intervals['START']>cent_start)&(intervals['END']<cent_end))|
                                                   ((intervals['START']<cent_end)&(intervals['END']>cent_end)))].copy()

        merged=pd.concat([merged,tmp])
                    
    print('intervals merged to '+str(target_size)+' from '+str(current_size))
    print('centromeric regions masked')
    return merged

## determine sample sex from read counts data
### output corresponds to approximate copies of the X chromosome
#### relative to the number of copies of other chromosomes in the genome --> 1 indicates male 2 indicates female
##### intakes a dataframe of with the read count information stored under column COUNT and 
###### chromosome information stored under 'CONTIG' where chromosome x is 'chrX'
def determineSampleSex(df):
    chrlist = []
    for i in range(1, 22):
        chrlist.append('chr' + str(i))
    # df = pd.read_csv(file, sep='\t')
    medianx = int(df[df['CONTIG'] == 'chrX']['COUNTS'].median())
    median1to22 = int(df[(df['CONTIG'].isin(chrlist))]['COUNTS'].median())
    numXAlleles = int(2/round(median1to22/medianx))

    return numXAlleles
    
def make_reference_bins(chrom_lengths,chrom_names,binsize=5e6):
    ## make reference bins for regions of interest given chromosome sizes and a previously defined bin size
    ## default is 5 MB
    ## chrom_lengths should be a list of lengths, chrom_names is a list of chromosome labels
    ## returns dataframe of bins

    bin_df=pd.DataFrame()

    for i in np.arange(len(chrom_names)):
        binstarts=np.arange(0,chrom_lengths[i],binsize)

        for j in np.arange(len(binstarts)):
            if (binstarts[j+1]+binsize)<chrom_lengths[i]:
                temp_interval=pd.DataFrame({'contig':chrom_names[i],'start':binstarts[j],
                                       'end':min(binstarts[j]+binsize,chrom_lengths[i])},
                                      index=[0])
                bin_df=pd.concat([bin_df,temp_interval])
            else:
                temp_interval=pd.DataFrame({'contig':chrom_names[i],'start':binstarts[j],
                                       'end':chrom_lengths[i]},
                                      index=[0])
                bin_df=pd.concat([bin_df,temp_interval])
                break

    return bin_df
    
## takes the read count data and find a standardized copy ratio per bin
### readCounts : dataframe containing the read count data per bin [CONTIG START END COUNTS]
#### transform to fractional coverage
##### standardize by the median 
###### transform to log2 copy ratio
def standardizedCopyRatio(readCounts):
    totalrc=readCounts['COUNTS'].sum()
    readCounts['copyRatio']=readCounts['COUNTS']/totalrc #fractional coverage
    readCounts['copyRatio']=readCounts['copyRatio']/readCounts['copyRatio'].median()
    readCounts['copyRatio']=readCounts['copyRatio'].replace(0,0.000000001) #shift 0 to avoid -inf and divide by 0 issues
    readCounts['copyRatio']=np.log2(readCounts['copyRatio'].astype('float'))
    print('copy ratios standardized')
    return readCounts

## Intakes the Haplotype phase information and the AD of heterozygous sites (from ASEReadCounts)
### and outputs the phase allelic depth information in a dataframe of the following format
#### [CHROM, POS, GT, REF, ALT, REF_AD, ALT_AD]
##### HapFile is the file path of the haplotype phase information for the cell line 
###### ADFile is the file path of the AD info (output of ASEReadCounts)
def reformatAndMergeHapADinfo(hapFile, ADFile):
    #reformat hapFile
    hap_df = pd.read_csv(hapFile, sep='\t')
    hap_df = hap_df[hap_df['haplotype'] != 0] #remove 0 values, (0 = uncertain haplotype)
    hap_df['haplotype'] = np.where(hap_df['haplotype'] > 0, '0|1', '1|0') #convert + to 0|1 and - to 1|0
    hap_df.columns = ['CHROM', 'POS', 'GT'] #rename columns
    # display(hap_df)
    #reformat AD file (output of aseReadCounter)
    AD_df = pd.read_csv(ADFile, sep='\t')
    AD_df = AD_df[['contig','position','refAllele','altAllele','refCount','altCount']] #select needed columns
    AD_df.columns = ['CHROM', 'POS', 'REF', 'ALT', 'REF_AD', 'ALT_AD']
    # display(AD_df)

    #merge dataframes
    hapAD = hap_df.merge(AD_df, how='inner', on = ['CHROM', 'POS'])

    return hapAD

## intakes the AD and Haplotype information for variants and calculates the AF for each haplotype
### hapAD is a data frame with the information required [CHROM, POS, GT, REF, ALT, REF_AD, ALT_AD]
#### in the output data frame PH1_AF corresponds to the AF of the left GT in the GT field (GT = 1|0 or 0|1)
##### PH2_AF corresponds to the AF of the right GT in teh GT field (GT = 1|0 or 0|1)
def haplotypeSpecificAF(hapAD):
    hapAD[['GT_L', 'GT_R']] = hapAD['GT'].str.split('|', expand=True).astype(int)
    #set the AF equal to the AF of the left GT
    #if GT_L == 1 then the haplotype is 1|0 or reference at the location. Thus, use the ALT AD
    #if GT_R == 1 then the haplotype is 0|1 or alternate at the location. Thus, use the REF AD
    hapAD.loc[hapAD['GT_L'] == 1, 'AF'] = hapAD['ALT_AD']/(hapAD['REF_AD'] + hapAD['ALT_AD'])
    hapAD.loc[hapAD['GT_R'] == 1, 'AF'] = hapAD['REF_AD']/(hapAD['REF_AD'] + hapAD['ALT_AD'])
    hapAD = hapAD.dropna(subset=['AF']) #drops locations where AD = 0 (both ALT and REF AD are 0)
    #set PH1 to be the AF of the left GT
    hapAD = hapAD.rename({'AF':'PH1_AF'}, axis=1) # hapAD['PH1_AF'] = hapAD['AF'] --> copy warning
    #set PH2 to be the AF of the right GT
    hapAD['PH2_AF'] = 1 - hapAD['PH1_AF']
    hapAD = hapAD.drop(['GT_L', 'GT_R'], axis=1)
    return hapAD
    
def h5_to_tsv(input_h5):

    f=h5py.File(input_h5, 'r')
    
    # extract values
    rc_contig=f['intervals/indexed_contig_names']
    rc_index=f['intervals/transposed_index_start_end'][0].astype(int)
    rc_start=f['intervals/transposed_index_start_end'][1].astype(int)
    rc_end=f['intervals/transposed_index_start_end'][2].astype(int)
    rc_values=f['/counts/values'][0].astype(np.int64)

    rc_contig_vals=[rc_contig[i].decode('utf-8') for i in rc_index]

    cov_df=pd.DataFrame({'CONTIG':rc_contig_vals,
                 'START':rc_start,
                 'END':rc_end,
                 'COUNTS':rc_values},index=rc_index)
    
    return cov_df


def format_sizes(in_df,ref='hg38'):
    ## in_df: dataframe of chromosome sizes
    ## ref: reference genome
    if ref=='h19':
        in_df.loc[in_df['contig'].isin(['Y']),'size']=59373566   
    elif ref=='hg38':
        ## assign end position of q arm as size
        in_df=in_df[in_df['contig'].str.contains('q')]
        in_df['size']=in_df['right']

    return in_df

def main():

    os.environ["HDF5_USE_FILE_LOCKING"] = "FALSE"
    plt.rcParams['svg.fonttype'] = 'none'
    plt.rcParams['pdf.fonttype'] = 'truetype'
    plt.rcParams['ps.fonttype'] = 'truetype'

    GRCh38_cytobands="data/gBands.hg38.head.txt"
    #GRCh38_cytobands="../References/hg19/cytoBand.hg19.head.txt"

    ord_chr=['1','2','3','4','5','6','7','8','9','10',
            '11','12','13','14','15','16','17','18','19','20','21','22','X']
    
    cytobands, cytobands_all = read_cytobands(cytoband_file=GRCh38_cytobands, chrs=ord_chr)
    
    ## get column names for phased df
    
    sample_id=sys.argv[1]
    label_id=sys.argv[2]## input directory that has eagle outputs
    bin_convert=sys.argv[3]## change bin size of coverage file if it is different than desired coverage
    in_dir=sys.argv[4]## input directory that has 10kb read counts and het sites
    submitter_id=sys.argv[5] ## if there is an alternate identifier in the eagle VCF, change it to match sample_id, if not, submitter_id=sample_id
    

    phase_dict={}

    in_file=f'{in_dir}/{sample_id}_AllelicReadCounts_1kGP.tsv.gz'
    read_cov=f'{in_dir}/{sample_id}.tsv'

    chrlist=['1','2','3','4','5','6','7','8','9','10',
'11','12','13','14','15','16','17','18','19','20','21','22','X']

    ## metadata of TCGA cohort participants, to access from Terra
    participant=pd.read_csv('data/CCLE_phase.tsv',sep='\t')
    sex=participant.loc[participant['cell_line_name_stripped'].isin([sample_id]),'sex'].values[0]

    if bin_convert=="convert":
    #     # in_allelic_counts=pd.read_csv(in_file,sep='\t',header=None,skiprows=1,
    #     #                       names=['contig','position','refCount','altCount'])
    #     # in_allelic_counts['contig']='chr'+in_allelic_counts['contig'].astype(str)

    #     # in_allelic_counts.loc[in_allelic_counts['contig'].isin(['chr23']),'contig']='chrX'
        in_allelic_counts=pd.read_csv(in_file,sep='\t',compression='gzip')
        read_counts=pd.read_csv(read_cov,sep='\t',header=None)
        read_counts.columns=['CONTIG','START','END','COUNTS']
        read_counts=read_counts.dropna(subset=['CONTIG']).reset_index(drop=True)

        rolling_sums=read_counts.groupby('CONTIG').rolling(5).sum()

        read_counts_new=pd.DataFrame({'CONTIG':read_counts.loc[read_counts['END']%10e3==0,'CONTIG'],
                                 'START':(read_counts.loc[read_counts['END']%10e3==0,'END']-10e3).astype(int),
                                 'END':read_counts.loc[read_counts['END']%10e3==0,'END'],
                                 'COUNTS':rolling_sums.iloc[np.where(read_counts['END']%10e3==0)[0]]['COUNTS'].values.astype(int)})
    
        read_counts=read_counts_new.copy()
    
    #     # chrom_sizes=pd.read_table('/czdata/References/GRCh38/ChrArms.txt')
    
    #     # chrom_sizes['contig']=chrom_sizes['label']
        
    #     # chrom_sizes=format_sizes(chrom_sizes)
    #     # bin_df=make_reference_bins(chrom_sizes['size'].values,chrlist,binsize=10e3)
        
    #     # bin_df=bin_df.reset_index(drop=True)
    #     # af_df=pd.DataFrame()
    #     # for i,row in bin_df.iterrows():
    #     #     idx=(read_counts['CONTIG'].isin(['chr'+row['contig']]))&(read_counts['START']>row['start'])&(read_counts['END']<row['end'])
        
    #     #     temp_df=pd.DataFrame({'bin_id':[i],
    #     #         'CONTIG':'chr'+row['contig'],
    #     #                           'START':row['start'],
    #     #                           'END':row['end'],
    #     #                           'COUNTS':np.sum(read_counts.loc[idx,'COUNTS'])},index=[i])
    #     #     af_df=pd.concat([af_df,temp_df])
    
    #     # read_counts=af_df.copy()
    else:
        read_counts=pd.read_table(read_cov,header=None,names=['CONTIG','START','END','UNK','STRAND','SCORE','COUNTS'])

    #try:
    in_allelic_counts=pd.read_csv(in_file,sep='\t'#,compression='gzip'
    )
   
    namelist=['#CHROM','POS','ID','REF','ALT','QUAL','FILTER','INFO','FORMAT',f'{sample_id}'

    read_counts_10k=pd.DataFrame()
    for chrom in chrlist:
       
        try:
            phase=phase_dict[chrom]
        except KeyError:
            try: 
                phase_file=f'{label_id}_{chrom}.vcf.gz'
                phase=pd.read_csv(phase_file,sep='\t',compression='gzip',
                 skiprows=33,usecols=namelist)
                print("file eagle")
                phase=phase.rename(columns={'#CHROM':'contig','POS':'position','REF':'refAllele','ALT':'altAllele',
                                           f'{submitter_id}':f'{sample_id}'})
            except OSError:
                print(f'No phase file for {label_id}_{chrom}')
                continue

       merge_allele_counts=pd.merge(in_allelic_counts,
                         phase[['contig','position','ID','refAllele','altAllele',
                                'QUAL','FILTER','INFO',f'{sample_id}']],
                         on=['contig','position'])
        merge_allele_counts['totalCount']=merge_allele_counts['altCount']+merge_allele_counts['refCount']

        merge_allele_counts['allelic_fraction']=merge_allele_counts['altCount']/(merge_allele_counts['totalCount'])

        merge_allele_counts['GT']=merge_allele_counts[f'{sample_id}'].str.extract(r'([0-9]\|[0-9])',expand=False)
        merge_allele_counts=merge_allele_counts[~pd.isnull(merge_allele_counts['GT'])]
        merge_allele_counts=merge_allele_counts.reset_index(drop=True)

        merge_allele_counts[['GT_L','GT_R']]=merge_allele_counts['GT'].str.split('|',expand=True).astype(int)

        alt_het=merge_allele_counts[merge_allele_counts['GT_R']==1]
        merge_allele_counts.loc[merge_allele_counts['GT_R']==1,
          'allelic_fraction']=alt_het['refCount']/(alt_het['totalCount'])
          
        warnings.filterwarnings('ignore')

        sub_allele=merge_allele_counts[merge_allele_counts['contig'].isin([f'chr{chrom}'])]
        
        sub_counts=read_counts[read_counts['CONTIG'].isin([f'chr{chrom}'])]
        sub_counts=sub_counts.reset_index(drop=True)

        sub_counts['allelic_fraction']=np.nan
        for i,row in sub_counts.iterrows():
            sub_counts.loc[i,'allelic_fraction']=np.mean(sub_allele.loc[
                            sub_allele['position'].between(row['START'],row['END']),'allelic_fraction'])

        read_counts_10k=pd.concat([read_counts_10k,sub_counts])
        
    read_count_standardized=standardizedCopyRatio(read_counts_10k)
    read_count_standardized['normalized_coverage']=2**read_count_standardized['copyRatio']

    read_count_standardized['A']=read_count_standardized['normalized_coverage']*read_count_standardized['allelic_fraction']
    read_count_standardized['B']=read_count_standardized['normalized_coverage']*(1-read_count_standardized['allelic_fraction'])

    # sex=determineSampleSex(read_counts_10k)

    # if sex==1:
    #     print(f"{sample_id} male")
    #     read_count_standardized.loc[read_count_standardized['CONTIG'].isin(['chrX']),
    #          'A']=read_count_standardized.loc[read_count_standardized['CONTIG'].isin(['chrX']),'normalized_coverage']
    #     read_count_standardized.loc[read_count_standardized['CONTIG'].isin(['chrX']),
    #          'B']=np.nan
    # else:
    #     print(f"{sample_id} female")

    print(read_count_standardized)
    read_nocent=merge_intervals_mask_cent(1e4,read_count_standardized,GRCh38_cytobands)
    print(read_nocent)

    read_nocent=read_nocent[read_nocent['END'] % 10 != 1]
    read_nocent=read_nocent.reset_index(drop=True)

    median_CN=pd.concat([read_nocent['A'],read_nocent['B']]).median()
    read_nocent['A']=read_nocent['A']/median_CN
    read_nocent['B']=read_nocent['B']/median_CN

    read_nocent=read_nocent.rename(columns={"CONTIG": "contig", "START": "start",
                                                             "END":"end"})

    read_nocent.to_csv(f'{sample_id}_pre_AD_corrected_read_counts.txt',sep='\t',index=False)

    ord_chr=['1','2','3','4','5','6','7','8','9','10',
            '11','12','13','14','15','16','17','18','19','20','21','22','X']

    read_count_plot=read_nocent
    read_count_plot['contig']=read_count_plot['contig'].str.replace('chr', '', regex=False)
    read_count_plot=read_count_plot[read_count_plot['contig'].isin(ord_chr)]
    read_count_plot=read_count_plot.reset_index(drop=True)

    ord_chr_sub=[i for i in ord_chr if i in read_count_plot['contig'].values]

    cytobands['chr']=cytobands['chr'].str.replace('chr','',regex=False)

    plot_all(chrs=ord_chr_sub,cn=read_count_plot, cyto=cytobands, sample=f'{sample_id}', 
            seg=None, path=f'{sample_id}_total')

    print("pre_corrected")

    read_count=read_counts_10k
    chrlist=['chr1','chr2','chr3','chr4','chr5','chr6','chr7','chr8','chr9','chr10',
'chr11','chr12','chr13','chr14','chr15','chr16','chr17','chr18','chr19','chr20','chr21','chr22',
     'chrX']

    ## ensure correct order
    read_count_df=pd.DataFrame()
    for i in np.arange(len(chrlist)):
        sub_chrom=read_count[read_count['CONTIG'].isin([chrlist[i]])]
        read_count_df=pd.concat([read_count_df,sub_chrom])

    read_count=read_count_df
    ## make 5MB intervals
    chrom_sizes=pd.read_table('data/ChrArms.txt')

    chrom_sizes['contig']=chrom_sizes['label']

    chrom_sizes=format_sizes(chrom_sizes)
    bin_df=make_reference_bins(chrom_sizes['size'].values,chrlist)
    
    ## determine allelic balance in 5MB intervals
    bin_df=bin_df.reset_index(drop=True)
    af_df=pd.DataFrame()
    for i,row in bin_df.iterrows():
        idx=(read_count['CONTIG'].isin([row['contig']]))&(read_count['START']>row['start'])&(read_count['START']<row['end'])

        temp_df=pd.DataFrame({'bin_id':[i],
                         'data_count':np.sum(~np.isnan(read_count.loc[idx,'allelic_fraction'])),
                         'mAF_mean':np.nanmean(abs(0.5-read_count.loc[idx,'allelic_fraction'])),
                         'allelic_fraction_5mb_std':np.nanstd(read_count.loc[idx,'allelic_fraction'].values,
                                                             ddof=1)},index=[i])
        af_df=pd.concat([af_df,temp_df])

        af_df=af_df.sort_values(by=['bin_id'])
        
    threshold=0.07
    data_count_min=50


    balanced_df=bin_df[(af_df['allelic_fraction_5mb_std']<threshold)&(af_df['data_count']>=data_count_min)]
    balanced_df=balanced_df.reset_index(drop=True)


    aB=np.zeros(len(read_count.index))

    for i,row in balanced_df.iterrows():
        aB[(read_count['CONTIG'].isin([row['contig']]))&(
        read_count['START']>=row['start'])&(
        read_count['START']<row['end'])]=1

    read_count['allelic_balance']=aB
    
    balanced_df=read_count[(read_count['allelic_balance']==1)&(~np.isnan(read_count['allelic_fraction']))]
    balanced_df=balanced_df.reset_index(drop=True)
    #sorted_af=np.sort(balanced_df['allelic_fraction'])
    af_argsort=np.argsort(balanced_df['allelic_fraction'])
    sorted_af=balanced_df.loc[af_argsort,'allelic_fraction']
    #ecdf=np.arange(len(sorted_af))/len(sorted_af)

    ecdf=np.sort(af_argsort+1)/(np.max(af_argsort)+1)
    dev=np.empty(len(read_count.index))
    dev[:]=np.nan
    normal_range= ((~np.isnan(read_count['allelic_fraction'])) & (read_count['allelic_fraction'] <= np.max(
    balanced_df['allelic_fraction'])) & (read_count['allelic_fraction'] >= np.min(balanced_df['allelic_fraction'])))

    bins=np.digitize(read_count.loc[normal_range,'allelic_fraction'].values,sorted_af)-1
    bins[bins<0]=0
    dev[np.where(normal_range)[0]]=ecdf[bins]
    dev[read_count['allelic_fraction']>np.max(sorted_af)]=1-0.5/len(balanced_df.index)
    dev[read_count['allelic_fraction']<np.min(sorted_af)]=0.5/len(balanced_df.index)

    ## hack to prevent infinites, aligned with matlab
    dev[dev==1]=1-np.nanmin(dev)

    read_count['dev']=dev
    
    likelihood=0
    m=10
    delta=0.1
    interval=0
    empirical_p_list=np.ones(10)


    read_count['imbalance_likelihood']=0

    Metric=[]
    for contig in chrlist:
        chr_count=read_count[read_count['CONTIG'].isin([contig])]
        chr_count['imbalance_likelihood']=np.empty(len(chr_count.index))
        metric=np.empty(len(chr_count.index))
        metric[:]=np.nan
        no_na_idx=np.where(~np.isnan(chr_count['allelic_fraction']))[0]

        if len(no_na_idx)<m:
            Metric.extend(metric)
            continue
    
        chr_count_af=chr_count.iloc[no_na_idx,:]
        chr_count_af=chr_count_af.reset_index(drop=True)
        for i in np.arange(len(no_na_idx)-m/2):
            i=int(i)
             ## get smallest p-value from ecdf for two-sided test
            sample=chr_count_af.loc[max([0,i+1-m/2])+np.arange(m),'dev'].values
            sample=sample[np.where(~np.isnan(sample))[0]]
            switches=np.sum(np.diff(sample>0.5)!=0)
    
            metric[no_na_idx[i]]=np.sum(np.log(np.minimum(sample,1-sample)))-((
               m-switches)*np.log(1-delta)+switches*np.log(delta))

        metric[no_na_idx[int(len(no_na_idx)-m/2):len(no_na_idx)]]=metric[no_na_idx[int(len(no_na_idx)-m/2)-1]]

        Metric.extend(metric)

         
    read_count['imbalance_likelihood']=Metric
    
    thresh=-15
    window=100
    delta=0.05
    
    hap_list=[]
    switching_list=np.zeros((len(read_count['CONTIG'].unique()),2))
    
    #chrlist=read_count['contig'].unique()
    read_count=read_count.reset_index(drop=True)
    
    # left to right first
    for ci in np.arange(0,len(chrlist)): 
        chrom=chrlist[ci]
        idx=np.where(read_count['CONTIG'].isin([chrom]))[0]
    
        bins=read_count.loc[idx,['CONTIG','START','END']]
        hap=np.ones(len(bins.index))
    
        sub_id=np.where((read_count.loc[idx,'imbalance_likelihood']<thresh)&~(np.isnan(
            read_count.loc[idx,'allelic_fraction'])))[0]
    
        if len(sub_id)<window:
            hap_list.extend(hap)
            switching_list[ci,:]=np.zeros(2)
            continue
    
        cov=read_count.loc[idx[sub_id],['CONTIG','normalized_coverage','allelic_fraction']]
        cov['bin_id']=sub_id
        cov=cov.reset_index(drop=True)
    
        switches=0
    
        for i in np.arange(0,(len(cov.index)-1)):
            left_window=np.arange(max(0,i-window),i+1)
    
            left_A=np.median(cov.loc[left_window,'normalized_coverage']*cov.loc[left_window,'allelic_fraction'])
            left_B=np.median(cov.loc[left_window,'normalized_coverage']*(1-cov.loc[left_window,'allelic_fraction']))
    
            aA=cov.loc[i+1,'normalized_coverage']*cov.loc[i+1,'allelic_fraction']
            aB=cov.loc[i+1,'normalized_coverage']*(1-cov.loc[i+1,'allelic_fraction'])
    
            if (min(abs(np.median(left_A)-aA),abs(np.median(left_B)-aB))-min(abs(np.median(left_A)-aB),abs(np.median(left_B)-aA)))>delta:
                cov.loc[(i+1):,'allelic_fraction']=1-cov.loc[(i+1):,'allelic_fraction']
                hap[cov['bin_id'][i]+1:]=-hap[cov['bin_id'][i]+1:]
                switches+=1
    
        switching_list[ci,0]=switches
    
        for i in np.arange(len(cov.index)-window)[::-1]:
            right_window=np.arange((i+1),min(i+window+1,len(cov.index)))
    
            right_A=np.median(cov.loc[right_window,'normalized_coverage']*cov.loc[right_window,'allelic_fraction'])
            right_B=np.median(cov.loc[right_window,'normalized_coverage']*(1-cov.loc[right_window,'allelic_fraction']))
    
            aA=cov.loc[i,'normalized_coverage']*cov.loc[i,'allelic_fraction']
            aB=cov.loc[i,'normalized_coverage']*(1-cov.loc[i,'allelic_fraction'])
    
            if (min(abs(np.median(right_A)-aA),abs(np.median(right_B)-aB))-min(abs(np.median(right_A)-aB),abs(np.median(right_B)-aA)))>delta:
                cov.loc[0:i,'allelic_fraction']=1-cov.loc[0:i,'allelic_fraction']
                hap[0:(cov.loc[i,'bin_id']+1)]=-hap[0:(cov.loc[i,'bin_id']+1)]
                switches+=1
    
        switching_list[ci,1]=switches
    
        hap_list.extend(hap)
        
    hap_array=np.array(hap_list)
    read_count['phased_AF']=read_count['allelic_fraction']*((1*hap_array)>=0) + (
    1-read_count['allelic_fraction'])*(1*(hap_array<0))
    read_count['haplotype']=hap_array

    read_count['B']=read_count['normalized_coverage']*(1-read_count['phased_AF'])
    read_count['A']=read_count['normalized_coverage']*(read_count['phased_AF'])
    
    # sex=determineSampleSex(read_counts_10k)

    if sex=='male':
        print(f"{sample_id} male")
        read_count.loc[read_count['CONTIG'].isin(['chrX']),
             'A']=read_count.loc[read_count['CONTIG'].isin(['chrX']),'normalized_coverage']
        read_count.loc[read_count['CONTIG'].isin(['chrX']),
             'B']=np.nan
    else:
        print(f"{sample_id} female")

    median_CN=np.nanmedian([read_count['A'],read_count['B']])
    read_count['A']=read_count['A']/median_CN
    read_count['B']=read_count['B']/median_CN

    read_count['position']=read_count['START']/1e6

     read_count.to_csv(f'{sample_id}_AD_corrected_read_counts.txt',sep='\t',index=False)


    hap_df=pd.DataFrame({'haplotype':hap_array})
    hap_df.to_csv(f'{sample_id}_AD_corrected_read_counts.txt',sep='\t',index=False)

    read_count_plot=read_count.copy()
    read_count_plot=read_count_plot.rename(columns={"CONTIG": "contig", "START": "start",
                                                                 "END":"end"})
    read_count_plot['contig']=read_count_plot['contig'].str.replace('chr', '', regex=False)
    read_count_plot=read_count_plot[read_count_plot['contig'].isin(ord_chr)]
    read_count_plot=read_count_plot.reset_index(drop=True)

    cytobands['chr']=cytobands['chr'].str.replace('chr','',regex=False)
    ord_chr_sub=[i for i in ord_chr if i in read_count_plot['contig'].values]
    plot_all(chrs=ord_chr_sub,cn=read_count_plot, cyto=cytobands, sample=f'{sample_id}', 
                    seg=None, path=f'{sample_id}')

if __name__=='__main__':
    main()
