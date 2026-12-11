## Time-varying effect---------------------------
## @Xiaoping Wu
## 2026-12-07

# --------------------------- Dictionaries ---------------------------
SNP="rs72760655"

##--------------------------- Target rules ---------------------------
rule all:
  input:
    expand('results/Time_varying/{snp}.bed',snp=SNP),
    expand('results/Time_varying/{snp}.bim',snp=SNP),
    expand('results/Time_varying/{snp}.fam',snp=SNP),
    expand("results/Time_varying/{snp}_pamm_effect.tsv",snp=SNP),
    expand("results/Time_varying/{snp}_pamm_plot.png",snp=SNP),
    expand("results/Time_varying/{snp}_pamm_plot_effect.tsv",snp=SNP)




##--------------------------- analysis rules -------------------------

rule filter_genotype:
  input:
    phe='/mnt/scratch/xiaoping/gestational_duration/results/release20250925_regenie_EUR_Mother_GAsurvival/phe.tsv',
    bed='/mnt/archive/moba/geno/HDGB-MoBaGenetics/2025.09.25/moba_genotypes_2025.09.25_common.bed',
    bim='/mnt/archive/moba/geno/HDGB-MoBaGenetics/2025.09.25/moba_genotypes_2025.09.25_common.bim',
    fam='/mnt/archive/moba/geno/HDGB-MoBaGenetics/2025.09.25/moba_genotypes_2025.09.25_common.fam'
  output:
    'results/Time_varying/{snp}.bed',
    'results/Time_varying/{snp}.bim',
    'results/Time_varying/{snp}.fam'
  params:
    bed='/mnt/archive/moba/geno/HDGB-MoBaGenetics/2025.09.25/moba_genotypes_2025.09.25_common',
    outfile='results/Time_varying/{snp}',
    snp='{snp}'
  log:
    "log/{snp}.log"
  threads: 5
  resources: mem_mb=10000
  conda:
    '../envs/plink2.yml'
  shell:
    """
    awk 'BEGIN{{OFS="\t"}} NR>1 {{print $1,$2}}' {input.phe} >{params.outfile}.id.tsv
    
    plink2 --bfile {params.bed} \
      --keep {params.outfile}.id.tsv \
      --snp {params.snp} \
      --threads {threads} \
      --memory {resources.mem_mb} \
      --make-bed \
      --out {params.outfile} \
      > {log} 2>&1
     """


rule pamm:
  input:
    bed='results/Time_varying/{snp}.bed',
    bim='results/Time_varying/{snp}.bim',
    fam='results/Time_varying/{snp}.fam',
    phe='/mnt/scratch/xiaoping/gestational_duration/results/release20250925_regenie_EUR_Mother_GAsurvival/phe.tsv',
    cov='/mnt/scratch/xiaoping/gestational_duration/results/release20250925_regenie_EUR_Mother_GAsurvival/cov.tsv'
  output:
    pamm_effect="results/Time_varying/{snp}_pamm_effect.tsv",
    pamm_plot="results/Time_varying/{snp}_pamm_plot.png",
    pamm_plot_effect="results/Time_varying/{snp}_pamm_plot_effect.tsv"
  log:
    "log/time_varying_{snp}.log"
  conda:
    "../envs/Rbase.yml"
  shell:
    """
      Rscript --vanilla ./workflow/scripts/survival_pamm.R \
      --bed {input.bed}  \
      --phe {input.phe} \
      --cov {input.cov} \
      --pamm_effect {output.pamm_effect} \
      --pamm_plot {output.pamm_plot} \
      --pamm_plot_effect {output.pamm_plot_effect} \
      >& {log}
    """
