##--------------------------Phasing, dissect MT, MnT, PT---------------------------
## @Xiaoping Wu
## 2026-12-09


##--------------------------- Dictionary ---------------------------

#chr9:116916214:A:C rs72760655 hg19
CHROM=9
left=115416214
right=118416214
snp="rs72760655"
##--------------------------- Target rules ---------------------------
rule all:
  input:
    "results/phased_haplotype_analysis/chr9_115416214_118416214.phased.vcf.gz",
    "results/phased_haplotype_analysis/haplotype_regression_rs72760655.tsv",
    "results/phased_haplotype_analysis/haplotype_plot_rs72760655.png",
    "results/phased_haplotype_analysis/diagonal_equal_prior_assignments_rs72760655.csv",
    "results/phased_haplotype_analysis/diagonal_mixture_prior_assignments_rs72760655.csv"
      
##--------------------------- analysis rules -------------------------

rule plink_to_vcf:
  input:
    bed="/mnt/archive/moba/geno/HDGB-MoBaGenetics/2025.09.25/moba_genotypes_2025.09.25_common.bed",
    fam="/mnt/archive/moba/geno/HDGB-MoBaGenetics/2025.09.25/moba_genotypes_2025.09.25_common.fam",
    bim="/mnt/archive/moba/geno/HDGB-MoBaGenetics/2025.09.25/moba_genotypes_2025.09.25_common.bim",
    pedid="/mnt/scratch/xiaoping/gestational_duration/results/phasing/pedid.tsv"
  output:
    vcf = temp("results/phased_haplotype_analysis/chr9_115416214_118416214.unphased.vcf.gz"),
    tbi=temp("results/phased_haplotype_analysis/chr9_115416214_118416214.unphased.vcf.gz.tbi")
  params:
    bed="/mnt/archive/moba/geno/HDGB-MoBaGenetics/2025.09.25/moba_genotypes_2025.09.25_common",
    vcf="results/phased_haplotype_analysis/chr9_115416214_118416214.unphased"
  log:
    "log/phasing_plink_chr9_115416214_118416214.log"
  conda:
    '../envs/plink2.yml'
  threads: 4
  resources:
    mem_mb=10000
  shell:
    """
      /usr/bin/time \
      -f $'\nElapsed time: %E\nCPU usage: %P\nPeak memory: %M KB\nExit status: %x' \
         plink2 \
            --bfile {params.bed} \
            --keep {input.pedid} \
            --chr 9 \
            --from-bp 115416214 \
            --to-bp 118416214 \
            --memory {resources.mem_mb} \
            --export vcf id-paste=iid \
            --threads {threads} \
            --out {params.vcf} \
            > {log} 2>&1
            
        echo "PLINK2 finished: $(date)"
          
          bcftools +fill-tags \
            {params.vcf}.vcf \
            --threads {threads} \
            -Oz \
            -o {output.vcf} \
            -- \
            -t AC,AN

        echo "bcftools finished: $(date)"
        
        tabix -f -p vcf {output.vcf}
        
        echo "Indexing finished: $(date)"
        rm {params.vcf}.vcf
    """


rule phase_region:
  input:
    vcf = "results/phased_haplotype_analysis/chr9_115416214_118416214.unphased.vcf.gz",
    tbi="results/phased_haplotype_analysis/chr9_115416214_118416214.unphased.vcf.gz.tbi",
    ped = "/mnt/scratch/xiaoping/gestational_duration/results/phasing/ped.tsv",
    gmap="/mnt/scratch/xiaoping/resource/shapeit5/chr9.b37.gmap.gz"
  output:
    phased = "results/phased_haplotype_analysis/chr9_115416214_118416214.phased.vcf.gz",
    tbi="results/phased_haplotype_analysis/chr9_115416214_118416214.phased.vcf.gz.tbi"
  params:
    phased = "results/phased_haplotype_analysis/chr9_115416214_118416214.phased.bcf"
  log:
    "log/phasing_shapeit_chr9_115416214_118416214.log"
  threads: 4
  conda:
    '../envs/shapeit5.yml'
  shell:
    """
      
      echo "Start: $(date)"
      /usr/bin/time \
      -f $'\nElapsed time: %E\nCPU usage: %P\nPeak memory: %M KB\nExit status: %x' \
        SHAPEIT5_phase_common \
            --input {input.vcf} \
            --pedigree {input.ped} \
            --region 9:115416214-118416214 \
            --map {input.gmap} \
            --output {params.phased} \
            --thread {threads}  \
            > {log} 2>&1
        
        echo "End shapit5: $(date)"
        
        bcftools view \
        -Oz \
        -o {output.phased} {params.phased}
        
        echo "convert bcf to vcf finished: $(date)"
        
      tabix -f -p vcf {output.phased}
      echo "Indexing finished: $(date)"
      
      rm -f {params.phased} {params.phased}.csi
      echo "End BCFtoVCF: $(date)"
    """


rule extract_f_m:
  'Extract GT from VCF file for a subset of genetic variants.'
  input:
    f="/mnt/scratch/xiaoping/gestational_duration/results/maternal_fetal/haplotype_analysis/unrelated_f.tsv",
    m="/mnt/scratch/xiaoping/gestational_duration/results/maternal_fetal/haplotype_analysis/unrelated_m.tsv",
    vcf="results/phased_haplotype_analysis/chr9_115416214_118416214.phased.vcf.gz"
  output:
    f=temp("results/phased_haplotype_analysis/hap_f_rs72760655.tsv"),
    m=temp("results/phased_haplotype_analysis/hap_m_rs72760655.tsv")
  conda:
    "../envs/plink2.yml"
  shell:
    """
      
      bcftools query \
            -H \
            -S {input.f} \
            -i 'ID="rs72760655"' \
            -f '%CHROM\t%POS\t%ID\t%REF\t%ALT[\t%GT]\n' \
            {input.vcf} \
            > {output.f}
            
      bcftools query \
            -H \
            -S {input.m} \
            -i 'ID="rs72760655"' \
            -f '%CHROM\t%POS\t%ID\t%REF\t%ALT[\t%GT]\n' \
            {input.vcf} \
            > {output.m}
            
    """

rule haplotype_analysis:
  input:
    vcf_m="results/phased_haplotype_analysis/hap_m_rs72760655.tsv",
    vcf_f="results/phased_haplotype_analysis/hap_f_rs72760655.tsv",
    duo="/mnt/scratch/xiaoping/gestational_duration/results/maternal_fetal/haplotype_analysis/unrelated_duo.tsv",
    phe="/mnt/scratch/xiaoping/gestational_duration/results/release20250925_regenie_EUR_Child_GA/phe.tsv",
    cov="/mnt/scratch/xiaoping/gestational_duration/results/release20250925_regenie_EUR_Child_GA/cov.tsv"
  output:
    out_regression = "results/phased_haplotype_analysis/haplotype_regression_rs72760655.tsv",
    out_qc = "results/phased_haplotype_analysis/haplotype_qc_rs72760655.tsv"
  params:
    snp="rs72760655"
  log:
    "log/haplotype_analysis_regession_rs72760655.log"
  conda:
    "../envs/Rbase.yml"
  shell:
    """
      Rscript --vanilla ./workflow/scripts/phased_haplotype_analysis.R \
      --vcf_m {input.vcf_m} \
      --vcf_f {input.vcf_f}  \
      --duo {input.duo} \
      --phe {input.phe} \
      --cov {input.cov} \
      --snp {params.snp} \
      --out_regression {output.out_regression} \
      --out_qc {output.out_qc} \
      >& {log}
    """

rule haplotype_plot:
  input:
    haplotype_effect = "results/phased_haplotype_analysis/haplotype_regression_rs72760655.tsv"
  output:
    out_plot = "results/phased_haplotype_analysis/haplotype_plot_rs72760655.png"
  log:
    "log/haplotype_analysis_plot_rs72760655.log"
  conda:
    "../envs/Rbase.yml"
  shell:
    """
      Rscript --vanilla ./workflow/scripts/phased_haplotype_analysis_plot.R \
      --haplotype_effect {input.haplotype_effect} \
      --out_plot {output.out_plot} \
      >& {log}
    """
    
rule haplotype_effect_clustering:
  'define effect origin by assign the variants to eight clusters according to Decode BW paper'
  input:
    haplotype_effect = "results/phased_haplotype_analysis/haplotype_regression_rs72760655.tsv"
  output:
    equal_prior = "results/phased_haplotype_analysis/diagonal_equal_prior_assignments_rs72760655.csv",
    mixture_prior = "results/phased_haplotype_analysis/diagonal_mixture_prior_assignments_rs72760655.csv"
  params:
    outdir="results/phased_haplotype_analysis/"
  log:
    "log/haplotype_clustering_rs72760655.log"
  conda:
    "../envs/Rbase.yml"
  shell:
    """
      Rscript --vanilla ./workflow/scripts/phased_haplotype_analysis_clustering.R \
      --haplotype_effect {input.haplotype_effect} \
      --outdir {params.outdir} \
      >& {log}
    """
