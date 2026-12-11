## get LD R2 with lead snp rs72760655

awk -F "\t" '$11>=0.8 {print $1}' results/colocalization/eQTL_catalogue_snp_level_20261130.tsv|sort|uniq >results/colocalization/snp_pph_0.8.txt
echo rs72760655 >>results/colocalization/snp_pph_0.8.txt

plink2 \
  --bfile /mnt/scratch/xiaoping/resource/MAGMA/g1000_eur/g1000_eur \
  --extract results/colocalization/snp_pph_0.8.txt \
  --ld-snp rs72760655 \
  --r2-unphased \
  --ld-window 999999 \
  --ld-window-kb 3000 \
  --ld-window-r2 0 \
  --out results/colocalization/ld_rs72760655