@Xiaoping Wu

2025/08/20 - 2026/12/11

## Colocalization for COL27A1 region 

### First round 20250829

Colocalization is used to verify whether two association signals - from GWAS and eQTL studies, in the same genomic region are likely to be driven by the same causal variant.

* We selected the GWAS summary statistics from Moba data (DOI: 10.1101/2025.06.17.25329777) for COL27A1 region, chr9: 115 416 257 – 118 415 208 (hg19)

* eQTL data was downloaded from eQTL Catalogue database (https://www.ebi.ac.uk/eqtl/).

* R package coloc was used for colocalization. posterior probability PPH4 > 0.8 indicating same causal variant for two traits: GWAS and eQTL.

code: coloc_eQTL.smk


### Second round 2061130
GWAS summary statistics from meta analysis: /mnt/scratch/xiaoping/resource/GWAS_sumstats/Maternal_GWAMA_GAraw.txt.gz based on Pol et al's paper:https://doi.org/10.1038/s41588-023-01343-9

lead SNP here is: rs7023208

from Haploreg, rs72760655 looks more functional.

Rerun coloc(). 

code: coloc_eQTL_20261130.smk


### Thrid round 2061208
eQTL database updated with release 8

GWAS summary statistics using /mnt/scratch/xiaoping/resource/GWAS_sumstats/Maternal_GWAMA_GAraw.txt.gz

code: coloc_eQTL_r8.smk


## rs72760655 and rs1469598 haplotype analysis  20250918
haplotype: rs72760655 and rs1469598 from first round of coloc, check which SNP has larger effect

Genetic Data: /mnt/archive/moba/geno/MobaPsychgenReleaseMarch23/MoBaPsychGen_v1/

code: haplotype_analysis.smk


## Ttime-varying effect for rs72760655 by PAMM
time_varying.smk


## effect_origin for rs72760655 - haplotype analysis
code: phased_haplotype_analysis.smk


## tissue and cell type expression 2026-12-08

### first round 2026/09
Based on paper: https://doi.org/10.1038/s41586-026-10316-x



### second round 2026/12
based on HPA, we got tissue expression level

based on https://doi.org/10.1038/s41586-026-10316-x, we got pregnancy related cell type expression. First round plot didn't normalized correctly.

plot_RNA_expression_HPA_and_singleCell.R

RNA_expression_pseudobulk_20261208.R

RNA_expression_pseudobulk_20261208.py

## plots for paper
regional plot: locuszoom_plot.R

time-varying plot: pamm_plot.R

RNA expression plot: plot_RNA_expression_HPA_and_singleCell.R

combine regional plot + functional plot + haplotype plot + time-varying plot: combine_locusPlot_pammPlot_haplotypePlot.R

combine RNA expression in tissue + cell type: plot_RNA_expression_HPA_and_singleCell.R







