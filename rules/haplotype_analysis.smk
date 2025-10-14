rule genoID:
  input:
    fam="/mnt/archive/moba/geno/MobaPsychgenReleaseMarch23/MoBaPsychGen_v1/MoBaPsychGen_v1-ec-eur-batch-basic-qc.fam",
    phe="data/phe_mor.tsv",
    vcf="/mnt/archive/moba/geno/MobaPsychgenReleaseMarch23/phased_pol/phased-MoBaPsychGen-chr9.vcf.gz"
  output:
    "results/haplotype/rs72760655_rs1469598.tsv"
  params:
    "results/haplotype/rs72760655_rs1469598"
  log:
    "log/haplotype_rs72760655_rs1469598_geno.log"
  shell:
    """
      chmod +x ./workflow/scripts/haplotype_analysis_extractSNP.sh
      ./workflow/scripts/haplotype_analysis_extractSNP.sh {input.fam} {input.phe} {input.vcf} {params}  >& {log}
    """

rule haplotype_analysis:
  input:
    "data/phe_mor.tsv",
    "data/cov_mor.tsv",
    "results/haplotype/rs72760655_rs1469598.tsv"
  output:
    "results/haplotype/effect_rs72760655_rs1469598.txt"
  log:
    "log/haplotype_rs72760655_rs1469598.log"
  shell:
    """
    Rscript --vanilla ./workflow/scripts/haplotype_effect.R \
      --phe {input[0]} \
      --cov {input[1]} \
      --geno {input[2]} \
      --effect {output} \
    >& {log}
    """
