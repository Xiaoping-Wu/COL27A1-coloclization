#!/usr/bin/env bash

set -euo pipefail

input_file=$(realpath "$1")
output_file=$(realpath "$2")
manifest=$(realpath "$3")

tmp=$(mktemp)
trap 'rm -f "$tmp"' EXIT

# Combine coloc results and keep PP.H4 >= 0.8
awk -F '\t' 'BEGIN{OFS="\t"}
    NR==1 || (FNR>1 && ($9+0)>=0.8)
' "$input_file"/*_pph.tsv > "$tmp"

# Join with metadata by dataset_id
export LC_ALL=C

join -t $'\t' --header -1 1 -2 2 \
    <(head -n 1 "$tmp"; tail -n +2 "$tmp" | sort -t $'\t' -k1,1) \
    <(head -n 1 "$manifest"; tail -n +2 "$manifest" | sort -t $'\t' -k2,2) \
    > "$output_file"

echo "Output: $output_file"
echo "Number of colocalised traits: $(awk 'END{print NR-1}' "$output_file")"