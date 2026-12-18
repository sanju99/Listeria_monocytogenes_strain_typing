#!/bin/bash
set -e

METADATA_BASE="https://ftp.ncbi.nlm.nih.gov/pathogen/Results/Listeria/latest_snps/Metadata"
CLUSTERS_BASE="https://ftp.ncbi.nlm.nih.gov/pathogen/Results/Listeria/latest_snps/Clusters"

data_dir="../data"
manifest="$data_dir/latest_release_files.txt"

mkdir -p "$data_dir"

# Get latest NCBI filenames
get_latest_file() {
    local base=$1 pattern=$2
    local file

    file=$(curl -fsSL "$base/" | grep -oE "$pattern" | sort -V | tail -n 1)

    if [ -z "$file" ]; then
        echo "ERROR: Could not find file matching $pattern" >&2
        exit 1
    fi

    echo "$file"
}

metadata_file=$(get_latest_file "$METADATA_BASE" 'PDG000000001\.[0-9]+\.metadata.tsv')
isolates_file=$(get_latest_file "$CLUSTERS_BASE" 'PDG000000001\.[0-9]+\.reference_target.all_isolates.tsv')
new_isolates_file=$(get_latest_file "$CLUSTERS_BASE" 'PDG000000001\.[0-9]+\.reference_target.new_isolates.tsv')
distances_file=$(get_latest_file "$CLUSTERS_BASE" 'PDG000000001\.[0-9]+\.reference_target.SNP_distances.tsv')

# Check that all files belong to the same NCBI release
release=$(echo "$metadata_file" | grep -oE '[0-9]+' | tail -n 1)

for file in "$isolates_file" "$new_isolates_file" "$distances_file"; do
    file_release=$(echo "$file" | grep -oE '[0-9]+' | tail -n 1)
    if [ "$file_release" != "$release" ]; then
        echo "ERROR: NCBI files do not share the same release number." >&2
        exit 1
    fi
done

# Write current release filenames to temporary manifest
current_manifest="$data_dir/current_release_files.tmp"
printf '%s\n' "$metadata_file" "$isolates_file" "$new_isolates_file" "$distances_file" > "$current_manifest"

# Skip if release filenames have not changed
if [ -f "$manifest" ] && cmp -s "$current_manifest" "$manifest"; then
    echo "No new NCBI release. Checking for missing files."
else
    echo "New NCBI release detected: $release"
fi

# Create release-specific output directory
out_dir="$data_dir/latest_release"
mkdir -p "$out_dir"

echo "Downloading data to $out_dir"

download_file() {
    local base=$1 file=$2 output=$3

    if [ -f "$out_dir/$output" ]; then
        echo "$output already exists. Skipping."
        return
    fi

    echo "Downloading $output..."
    curl -fL "$base/$file" -o "$out_dir/$output.tmp"
    mv "$out_dir/$output.tmp" "$out_dir/$output"
}

download_file "$METADATA_BASE" "$metadata_file" metadata.tsv
download_file "$CLUSTERS_BASE" "$isolates_file" all_isolates.tsv
download_file "$CLUSTERS_BASE" "$new_isolates_file" new_isolates.tsv

# Handle compressed or uncompressed SNP distances
if [ ! -f "$out_dir/SNP_distances.tsv.gz" ]; then
    if [ -f "$out_dir/SNP_distances.tsv" ]; then
        gzip "$out_dir/SNP_distances.tsv"
    else
        download_file "$CLUSTERS_BASE" "$distances_file" SNP_distances.tsv
        gzip "$out_dir/SNP_distances.tsv"
    fi
else
    echo "SNP_distances.tsv.gz already exists. Skipping."
fi

# Update manifest only after all downloads succeed
mv "$current_manifest" "$manifest"

echo "Download of NCBI release $release complete."