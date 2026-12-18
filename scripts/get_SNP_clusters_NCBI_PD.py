import os, glob, subprocess
import numpy as np
import pandas as pd

# I manually downloaded this file from NCBI pathogen detection website: https://www.ncbi.nlm.nih.gov/pathogens/tree/#Listeria
# I put all 366 samples to search in a string in the search field, and it returned all samples, even those that don't a cluster at the time of searching
NCBI_SNP_clusters = pd.read_csv("../data/NCBI_PD/SNP_clusters.csv").rename(columns={'SNP cluster': 'SNP_cluster'})
NCBI_SNP_clusters[['Sample', 'SRA_ID']] = NCBI_SNP_clusters['Isolate identifiers'].str.replace('"', '').str.split(',', expand=True)

# download SNP cluster data from NCBI FTP
for cluster in NCBI_SNP_clusters.dropna(subset='SNP_cluster').SNP_cluster.unique():

    output_file = f"data/NCBI_PD/{cluster}.tar.gz"
    output_dir = f"data/NCBI_PD/{cluster}"
    
    if not os.path.isfile(output_file):
        subprocess.run(f"curl https://ftp.ncbi.nlm.nih.gov/pathogen/Results/Listeria/latest_snps/SNP_trees/{cluster}.tar.gz --output {output_file}", shell=True)
    else:
        if not os.path.isdir(output_dir):
            os.mkdir(output_dir)
            subprocess.run(f"tar -xzvf {output_file} -C {output_dir}", shell=True)
        else:
            os.remove(output_file)


# gunzip the {cluster}.dnapars_input.dnapars.gz file and convert it to FASTA format for snp-dists
dna_pars_files = glob.glob("../data/NCBI_PD/*/*dnapars*")

for fName in dna_pars_files:

    # read in the dna pars file, which is space-separated
    df_dnapars = pd.read_csv(fName, sep=' ', compression='gzip')
    df_dnapars.columns = ['Sample', 'Seq']

    # extract the cluster name
    cluster = os.path.basename(fName).split('.dnapars')[0]

    # write the data to a FASTA file so that we can run snp-dists
    with open(f"../data/NCBI_PD/{cluster}/{cluster}.SNP_sites.fasta", "w+") as file:
        
        for i, row in df_dnapars.iterrows():
            file.write(f">{row['Sample']}\n")
            file.write(f"{row['Seq']}\n")


# then run the following from the snakemake env on the command line
for dir_name in /Users/szk017/Documents/Projects/Listeria/data/NCBI_PD/*/; do
    cluster=$(basename "$dir_name")
    echo "$cluster"
    snp-dists -c "${dir_name}/${cluster}.SNP_sites.fasta" > "${dir_name}/${cluster}.SNP_dists.csv"
done