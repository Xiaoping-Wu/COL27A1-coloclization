## Fine mapping by Susie, XXXX need ID used for gwas---------------------------
## @Xiaoping Wu
## 2026-01-08


# --------------------------- Dictionaries ---------------------------



##--------------------------- Target rules ---------------------------
rule run_finemapping:
  input:
    "results/finemapping/COL27A1_susie_indiv.tsv",
    "results/finemapping/COL27A1_susie_sumstats.tsv"
        
rule run_filter:
  input:
    'results/finemapping/COL27A1.bed',
    'results/finemapping/COL27A1.bim',
    'results/finemapping/COL27A1.fam'

##--------------------------- analysis rules -------------------------
rule filter:
  'filter genotype for each Locus'
  input:
    sumstats='data/COL27A1_region_meta.txt',
    phe="data/parityall_phenofile.txt",
    bed='/mnt/archive/moba/geno/MobaPsychgenReleaseMarch23/MoBaPsychGen_v1/MoBaPsychGen_v1-ec-eur-batch-basic-qc.bed',
    bim='/mnt/archive/moba/geno/MobaPsychgenReleaseMarch23/MoBaPsychGen_v1/MoBaPsychGen_v1-ec-eur-batch-basic-qc.bim',
    fam='/mnt/archive/moba/geno/MobaPsychgenReleaseMarch23/MoBaPsychGen_v1/MoBaPsychGen_v1-ec-eur-batch-basic-qc.fam'
  output:
    bed='results/finemapping/COL27A1.bed',
    bim='results/finemapping/COL27A1.bim',
    fam='results/finemapping/COL27A1.fam'
  params:
    bed= '/mnt/archive/moba/geno/MobaPsychgenReleaseMarch23/MoBaPsychGen_v1/MoBaPsychGen_v1-ec-eur-batch-basic-qc',
    outfile= 'results/finemapping/COL27A1'
  threads: 5
  resources: mem_mb=10000
  conda:
    '../envs/plink2.yml'
  shell:
    '''
    jobid=$$
    mkdir -p "tmp/job{jobid}"
    awk 'NR>1  {{print $3}}' {input.sumstats} >tmp/job{jobid}/snp.txt
    awk 'NR>1' {input.phe} >tmp/job{jobid}/id.txt
    plink2 --bfile {params.bed} --keep tmp/job{jobid}/id.txt --extract tmp/job{jobid}/snp.txt --make-bed --out {params.outfile}
    '''
        
rule fine_mapping_sumstats:
  input:
    sumstats='data/COL27A1_region_meta.txt',
    bed='results/finemapping/COL27A1.bed',
    bim='results/finemapping/COL27A1.bim',
    fam='results/finemapping/COL27A1.fam',
    phe="data/parityall_phenofile.txt"
  output:
    "results/finemapping/COL27A1_susie_sumstats.tsv"
  log:
    "log/finemapping_COL27A1_susie_sumstats.log"
  threads: 4
  resources: mem_mb=10000
  conda:
    '../envs/Rbase.yml'
  shell:
    '''
    Rscript --vanilla ./workflow/scripts/susie_sumstats_COL27A1.R \
            	--sumstats {input.sumstats} \
            	--phe {input.phe} \
            	--bed {input.bed} \
            	--out {output} \
            	>& {log}
    '''

rule fine_mapping_indiv:
  input:
    sumstats='data/COL27A1_region.txt',
    bed='results/finemapping/COL27A1.bed',
    bim='results/finemapping/COL27A1.bim',
    fam='results/finemapping/COL27A1.fam',
    phe="data/parityall_phenofile.txt"
  output:
    "results/finemapping/COL27A1_susie_indiv.tsv"
  log:
    "log/finemapping_COL27A1_susie_indiv.log"
  threads: 4
  resources: mem_mb=10000
  conda:
    '../envs/Rbase.yml'
  shell:
    '''
    Rscript --vanilla ./workflow/scripts/susie_indiv_COL27A1.R \
            	--sumstats {input.sumstats} \
            	--phe {input.phe} \
            	--bed {input.bed} \
            	--out {output} \
            	>& {log}
    '''
