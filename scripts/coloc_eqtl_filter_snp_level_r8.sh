#!/usr/bin/env bash

set -euo pipefail

input_file=$(realpath "$1")
output_file=$(realpath "$2")
manifest=$(realpath "$3")

tmp=$(mktemp)
trap 'rm -f "$tmp"' EXIT

# Combine and filter SNP-level results
for file in "$input_file"/*_snp_level.tsv.gz; do

    echo "Processing: $file" >&2

    zcat "$file" | awk -F '\t' 'BEGIN{OFS="\t"}
        NR==1 || (NR>1 && ($11+0)>=0.8)
    '

done | awk -F '\t' 'NR==1 || $1!="snp"' > "$tmp"

# Join with eQTL Catalogue metadata by dataset_id
export LC_ALL=C

join -t $'\t' --header -1 15 -2 2 \
    <(head -n 1 "$tmp"; tail -n +2 "$tmp" | sort -t $'\t' -k15,15) \
    <(head -n 1 "$manifest"; tail -n +2 "$manifest" | sort -t $'\t' -k2,2) \
    > "$output_file"

echo "Output: $output_file"
echo "Number of retained SNP associations: $(awk 'END{print NR-1}' "$output_file")"