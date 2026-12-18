import numpy as np
import pandas as pd
import argparse
import subprocess

parser = argparse.ArgumentParser()

parser.add_argument("-d", dest="data_dir", type=str, default="../data/latest_release", help='Directory containing the most recent data release')
parser.add_argument("--SNP_max", dest='SNP_dist_max', type=str, default=10, help="SNP maximum for clustered isolates")
parser.add_argument("-o", dest="output_dir", type=str, required=True, help='Output directory')

args = parser.parse_args()
data_dir = args.data_dir
SNP_dist_max = args.SNP_dist_max
output_dir = args.output_dir


########################## STEP 0: READ IN DATA FROM THE MOST RECENT NCBI RELEASE ##########################


df_metadata = pd.read_csv(f"{data_dir}/metadata.tsv", sep='\t', low_memory=False).dropna(axis=1, how='all')

relevant_cols = ['biosample_acc', 'target_acc', 'sample_name', 'sequenced_by', 'project_name', 'bioproject_acc',
                 'isolation_source', 'epi_type', 'collected_by', 'collection_date', 'geo_loc_name', 'source_type', 
                 'scientific_name', 'strain', 'asm_acc'
                ]

df_metadata = df_metadata[relevant_cols]

# this is the only one that I checked the date for and can fix. 
# the others really do just seem to be 2 different years separated by a slash
df_metadata.loc[df_metadata['collection_date']=='2022/1104', 'collection_date'] = '2022-11-04'

# so just NA those because pd.to_datetime can't handle them
df_metadata.loc[df_metadata['collection_date'].str.contains('/'), 'collection_date'] = np.nan
df_metadata['collection_date'] = df_metadata['collection_date'].replace('missing', np.nan)
df_metadata['collection_date'] = pd.to_datetime(df_metadata['collection_date'], format='mixed')

df_metadata['geo_loc_name'] = df_metadata['geo_loc_name'].str.replace(' ', '')
df_metadata.loc[df_metadata['collected_by'].str.contains('New York'), 'geo_loc_name'] = 'USA:NY'
df_metadata.loc[df_metadata['collected_by'].isin(['NYSDOH', 'NY']), 'geo_loc_name'] = 'USA:NY'
df_NYS = df_metadata.query("geo_loc_name.str.contains('NY')").reset_index(drop=True).dropna(axis=1, how='all')

df_all_isolates = pd.read_csv(f"{data_dir}/all_isolates.tsv", sep='\t')

# these are in alpha order, so target_acc_1 is always less than target_acc_2 in each row
df_SNP_dist = pd.read_csv(f"{data_dir}/SNP_distances.tsv.gz", sep='\t', compression='gzip', low_memory=False)

df_new_isolates = pd.read_csv(f"{data_dir}/new_isolates.tsv", sep='\t')


########################## STEP 1: GET NYS WASTEWATER SAMPLES ##########################


df_ww = df_NYS.query("isolation_source.str.contains('waste', case=False)")
print(f"{len(df_ww)} wastewater samples")

# merge with df_all_isolates, which contains clusters. all isolates should be in df_all_isolates
df_ww = df_ww.merge(df_all_isolates, on='target_acc')

df_strain_typing = []

for sample in df_ww.asm_acc.unique():
    df = pd.read_csv(f"{output_dir}/WW_genomes/{sample}/strain_typing.csv")
    df['asm_acc'] = sample

    assert df.Lineage.nunique() == 1
    df['ST'] = df['ST'].astype(str)

    if len(df) > 1:
        df_strain_typing.append(df[['asm_acc', 'Lineage']])
    else:
        df_strain_typing.append(df[['asm_acc', 'Lineage', 'CC', 'ST']])

df_strain_typing = pd.concat(df_strain_typing).reset_index(drop=True).drop_duplicates()

df_ww = df_ww.merge(df_strain_typing)

# save this
df_ww.to_csv(f"{output_dir}/wastewater_samples.csv", index=False)


########################## STEP 2: GET SAMPLES THAT ARE WITHIN N SNPS OF THE WW SAMPLES ##########################


df_samples_cluster_with_WW_samples = []

for i, row in df_ww.dropna(subset='PDS_acc').iterrows():

    cluster_id = row['PDS_acc']
    sample_id = row['target_acc']

    single_sample_SNP_dist = df_SNP_dist.query("PDS_acc==@cluster_id & (target_acc_1==@sample_id | target_acc_2==@sample_id)")[['PDS_acc', 'target_acc_1', 'target_acc_2', 'delta_positions_unambiguous']]
    
    # reorder sample names so that sample_id is always target_acc_1
    mask = single_sample_SNP_dist['target_acc_1'] != sample_id
    
    single_sample_SNP_dist.loc[mask, 'target_acc_2'] = single_sample_SNP_dist.loc[mask, 'target_acc_1'] # have to do this first
    single_sample_SNP_dist.loc[mask, 'target_acc_1'] = sample_id # have to do this second so that target_acc_1 isn't overwritten before accessing it in the above line

    # rename for ease and column merging to get metadata about the non-WW sample
    single_sample_SNP_dist.columns = ['SNP_cluster', 'WW_sample', 'target_acc', 'SNP_dist']

    df_WW_close_samples = single_sample_SNP_dist.query("SNP_dist <= @SNP_dist_max")

    # add metadata for the non-WW sample that is close
    df_WW_close_samples = df_WW_close_samples.merge(df_NYS, on='target_acc')

    if len(df_WW_close_samples) > 0:
        df_samples_cluster_with_WW_samples.append(df_WW_close_samples)

df_samples_cluster_with_WW_samples = pd.concat(df_samples_cluster_with_WW_samples).reset_index(drop=True)

# annotate PulseNet samples with another column for easy access
df_samples_cluster_with_WW_samples.loc[(df_samples_cluster_with_WW_samples['sample_name'].str.startswith('PN')) | (df_samples_cluster_with_WW_samples['strain'].str.startswith('PN')), 'PulseNet'] = 1
df_samples_cluster_with_WW_samples['PulseNet'] = df_samples_cluster_with_WW_samples['PulseNet'].fillna(0).astype(int)
assert len(df_samples_cluster_with_WW_samples.query("WW_sample == target_acc")) == 0

df_samples_cluster_with_WW_samples = df_samples_cluster_with_WW_samples.merge(df_ww[['target_acc', 'Lineage', 'CC', 'ST']].rename(columns={'target_acc': 'WW_sample'}))

# also save
df_samples_cluster_with_WW_samples.to_csv(f"{output_dir}/wastewater_close_samples.csv", index=False)


########################## STEP 3: SAVE THE NAMES OF THE GENOMES OF ALL WW SAMPLES ##########################


df_ww[['asm_acc']].to_csv(f"{output_dir}/assemblies_list.txt", sep='\t', header=None, index=False)