
rule genoID:
  input:
    fam="/mnt/archive/moba/geno/MobaPsychgenReleaseMarch23/MoBaPsychGen_v1/MoBaPsychGen_v1-ec-eur-batch-basic-qc.fam",
    phe="data/phe_{cohorts}.tsv",
    vcf="/mnt/archive/moba/geno/MobaPsychgenReleaseMarch23/phased_pol/phased-MoBaPsychGen-chr9.vcf.gz"
  output:
    "results/haplotype_{cohorts}/rs72760655_rs1469598.tsv"
  params:
    "results/haplotype_{cohorts}/rs72760655_rs1469598"
  conda:
    "../envs/plink2.yml"
  log:
    "log/haplotype_{cohorts}_rs72760655_rs1469598_geno.log"
  shell:
    """
      chmod +x ./workflow/scripts/haplotype_analysis_extractSNP.sh
      ./workflow/scripts/haplotype_analysis_extractSNP.sh {input.fam} {input.phe} {input.vcf} {params}  >& {log}
    """

rule haplotype_analysis:
  input:
    "data/phe_{cohorts}.tsv",
    "data/cov_{cohorts}.tsv",
    "results/haplotype_{cohorts}/rs72760655_rs1469598.tsv"
  output:
    "results/haplotype_{cohorts}/effect_rs72760655_rs1469598.txt"
  log:
    "log/haplotype_{cohorts}_rs72760655_rs1469598.log"
  conda:
    "../envs/Rbase.yml"
  shell:
    """
    Rscript --vanilla ./workflow/scripts/haplotype_effect.R \
      --phe {input[0]} \
      --cov {input[1]} \
      --geno {input[2]} \
      --effect {output} \
    >& {log}
    """
