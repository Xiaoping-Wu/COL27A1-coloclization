## colocalization for COL27A1 using GWAS sumstats from Pol et.al. 2023, eQTL data update to release 8 ---------------------------
## @Xiaoping Wu
## 2026-12-08


## define the main directory
#configfile: "workflow/config.yaml"
workdir: "/mnt/scratch/xiaoping/COL27A1/"

# --------------------------- Dictionaries ---------------------------

## define wildcards
import pandas as pd

# Read the manifest
metadata = pd.read_csv("/mnt/scratch/xiaoping/resource/eQTL/dataset_metadata_r8.tsv", sep='\t', header=0)

# Keep selected quantification methods
metadata = metadata[
    metadata["quant_method"].isin(["ge", "microarray", "aptamer"])
].copy()

# Map dataset_id to study_id
dataset_to_study = metadata.set_index(
    "dataset_id", verify_integrity=True
)["study_id"].to_dict()

dataset_id_list = metadata["dataset_id"].tolist()

# --------------------------- Target rules ---------------------------
rule all:
	input:
	  expand("results/colocalization/eQTL_catalogue_r8/{dataset_id}_pph.tsv",dataset_id=dataset_id_list),
	  expand("results/colocalization/eQTL_catalogue_r8/{dataset_id}_snp_level.tsv.gz",dataset_id=dataset_id_list),
	  "results/colocalization/eQTL_catalogue_pph_r8.tsv",
	  "results/colocalization/eQTL_catalogue_snp_level_r8.tsv"

rule download:
  input:
    expand("results/eQTL_catalogue/{dataset_id}_chr9.tsv",dataset_id=dataset_id_list),
    "results/colocalization/eQTL_catalogue_20261130/col27a1_region.txt"

##--------------------------- analysis rules --------------------------

rule download_and_query_tabix:
  "download eQTL data, need use http:// instead of https://, need to: conda install -c conda-forge pyarrow fsspec aiohttp to avoids both DuckDB's native HTTP connection problem and its filesystem compatibility issue"
  input:
    manifest="/mnt/scratch/xiaoping/resource/eQTL/dataset_metadata_r8.tsv"
  output:
    temp("results/eQTL_catalogue/{dataset_id}_chr9.tsv")
  params:
    study_id=lambda wc: dataset_to_study[wc.dataset_id],
    dataset_id=lambda wc: wc.dataset_id,
    chromosome="9",
    position=114153934,
    window=1500000
  conda:
    "../envs/python3.yml"
  threads: 1
  resources:
    download_slots=1
  log:
    "log/download_{dataset_id}.log"
  script:
    "../scripts/download_eQTL_r8.py"

#--resources download_slots=3 # download 3 job at once
#snakemake -s workflow/rules/coloc_eQTL_r8.smk --use-conda --resources download_slots=3  --keep-going -j 6
#--keep-going #allows Snakemake to continue executing other independent jobs even if one job fails.
#--retries 3 #automatically retry a failed job up to three additional times.

rule col27a1_region:
  input:
    gwas="/mnt/scratch/xiaoping/resource/GWAS_sumstats/Maternal_GWAMA_GAraw.txt.gz"
  output:
    "results/colocalization/eQTL_catalogue_20261130/col27a1_region.txt"
  shell:
    """
    zcat {input.gwas} | awk -F "\t" 'BEGIN {{OFS="\t"}} NR==1 || ($1==9 && $2>=115416257 && $2<=118415208) {{print $1,$2,$3,$4,$5,$6,$7,$8,$9,$10,$11}}' >{output}
		
    """
    
## colocalization
rule GTEx_eQTL_colocalization:
  input:
    gwas="results/colocalization/eQTL_catalogue_20261130/col27a1_region.txt",
    eqtl="results/eQTL_catalogue/{dataset_id}_chr9.tsv"
  params:
    dataset_id="{dataset_id}"
  output:
    pph="results/colocalization/eQTL_catalogue_r8/{dataset_id}_pph.tsv",
    snp_level="results/colocalization/eQTL_catalogue_r8/{dataset_id}_snp_level.tsv.gz"
  log:
    "log/coloc_r8_{dataset_id}.log"
  conda:
    "../envs/Rbase.yml"
  shell:
    """
		Rscript --vanilla workflow/scripts/coloc_eQTL_r8.R \
            	--gwas {input.gwas} \
            	--eqtl {input.eqtl} \
            	--dataset_id {params.dataset_id} \
            	--pph {output.pph} \
            	--snp_level {output.snp_level} \
            	2>&1 | tee {log}
    """



## summerize colocalization results
rule summary_eqtl_coloc:
  input:
    expand("results/colocalization/eQTL_catalogue_r8/{dataset_id}_pph.tsv",dataset_id=dataset_id_list),
    manifest="/mnt/scratch/xiaoping/resource/eQTL/dataset_metadata_r8.tsv"
  output:
    "results/colocalization/eQTL_catalogue_pph_r8.tsv"
  params:
    "results/colocalization/eQTL_catalogue_r8"
  log:
    "log/coloc_eqtl_merge_filter_r8.log"
  shell:
    """
      bash ./workflow/scripts/coloc_eqtl_filter_r8.sh {params} {output} {input.manifest} &> {log}
    """

## summerize SNP-level posterior probability
rule summary_eqtl_coloc_snp_level:
  input:
    files=expand("results/colocalization/eQTL_catalogue_r8/{dataset_id}_snp_level.tsv.gz",dataset_id=dataset_id_list),
    manifest="/mnt/scratch/xiaoping/resource/eQTL/dataset_metadata_r8.tsv"
  output:
    "results/colocalization/eQTL_catalogue_snp_level_r8.tsv"
  params:
    "results/colocalization/eQTL_catalogue_r8"
  log:
    "log/coloc_eqtl_merge_filter_snp_level_r8.log"
  shell:
    """
    bash ./workflow/scripts/coloc_eqtl_filter_snp_level_r8.sh {params} {output}  {input.manifest}  &> {log}
    """
