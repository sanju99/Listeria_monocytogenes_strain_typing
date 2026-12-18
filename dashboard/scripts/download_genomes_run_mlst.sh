#!/bin/bash
set -e

if [ "$#" -ne 2 ]; then
    echo "Usage: $0 <assembly_list.txt> <out_dir>" >&2
    exit 1
fi

assemblies_list=$1
out_dir=$2

if [ ! -f "$assemblies_list" ]; then
    echo "ERROR: File not found: $assemblies_list" >&2
    exit 1
fi

mkdir -p "$out_dir"

while IFS= read -r ASSEMBLY || [ -n "$ASSEMBLY" ]; do
    # Skip empty lines
    [ -z "$ASSEMBLY" ] && continue

    ASM_DIR=$out_dir/$ASSEMBLY
    mkdir -p $ASM_DIR

    if [ ! -f "$ASM_DIR/strain_typing.csv" ]; then

        # download genome using ncbi-datasets-cli
        datasets download genome accession "$ASSEMBLY" \
            --include genome \
            --filename "$ASSEMBLY.zip"

        # -o will overwrite an existing folder. -q is quiet mode
        unzip -oq "$ASSEMBLY.zip" -d "$ASSEMBLY"

        # move the genome FASTA file
        mv "$ASSEMBLY/ncbi_dataset/data/$ASSEMBLY/"*_genomic.fna "$ASM_DIR/genome.fasta"

        # delete the downloaded NCBI directory and the zip file
        rm -R "$ASSEMBLY"
        rm "$ASSEMBLY.zip"

        # run MLST typing
        mlst "$ASM_DIR/genome.fasta" --full --csv --outfile "$ASM_DIR/mlst.csv" -q
    
        # compare the MLST results with the reference profiles to get ST, CC, and lineage types
        python get_lineage_CC_from_mlst.py \
            -i "$ASM_DIR/mlst.csv" \
            -I ../references/mlst_profiles.tsv \
            -o "$ASM_DIR/strain_typing.csv"
    
        # don't save the genome file for space
        rm "$ASM_DIR/genome.fasta"
    
    fi

done < "$assemblies_list"

echo "All assemblies processed."