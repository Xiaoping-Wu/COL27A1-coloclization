## Analysis for COL27A1 ---------------------------
## @Xiaoping WU
## 2025-08-27


## define the main directory
workdir: "/mnt/scratch/xiaoping/COL27A1/"



rule all:
	input:
		"results/colocalization/eQTL_catalogue_pph.tsv",
		"results/colocalization/eQTL_catalogue_snp_level.tsv",
		"results/haplotype/effect_rs72760655_rs1469598.txt"
		
		
		
include: 'rules/coloc_eQTL.smk'
include: 'rules/haplotype_analysis.smk'
