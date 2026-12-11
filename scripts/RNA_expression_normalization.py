#!/usr/bin/env python3

import sys
import scanpy as sc
import numpy as np
import pandas as pd
from scipy import sparse


# =========================================================
# ARGUMENTS
# =========================================================

input_h5ad = "/mnt/scratch/xiaoping/resource/snPlacenta/scPlacenta_host.h5ad"
output_tsv = "results/snPlacenta/RNAexpression/COL27A1_expression_normalization.tsv"
gene_list = ["COL27A1"]

print("Input H5AD:", input_h5ad)
print("Output:", output_tsv)
print("Gene list:", gene_list)


# =========================================================
# SETTINGS
# =========================================================

celltype_col = "celltype_shortname"

# Minimum number of nuclei required to keep a
# sample x cell-type pseudobulk
MIN_CELLS = 20



genes = gene_list

# =========================================================
# 2. LOAD H5AD
# =========================================================

adata = sc.read_h5ad(
    input_h5ad
)


print("\nAnnData:")
print(adata)

print(
    "Shape:",
    adata.shape
)


# =========================================================
# 3. CHECK REQUIRED ANNDATA COLUMNS
# =========================================================

required_obs_columns = [
    "sample_id",
    "origin",
    "gestational_week",
    "gestational_age_group",
    celltype_col
]


missing_obs_columns = [
    col
    for col in required_obs_columns
    if col not in adata.obs.columns
]


if missing_obs_columns:
    raise ValueError(
        "Missing required adata.obs columns: "
        + ", ".join(missing_obs_columns)
    )


if "Gene_name" not in adata.var.columns:
    raise ValueError(
        "adata.var does not contain a 'Gene_name' column."
    )


# =========================================================
# 4. MAP GENE SYMBOLS TO MATRIX COLUMNS
# =========================================================
#
# Gene symbols are stored in:
#
# adata.var["Gene_name"]
#
# rather than necessarily in adata.var_names.
#

gene_names = (
    adata.var["Gene_name"]
    .astype(str)
    .values
)


gene_to_idx = {
    gene: idx
    for idx, gene in enumerate(gene_names)
}


# =========================================================
# 5. CHECK CANDIDATE GENES
# =========================================================

genes_present = [
    gene
    for gene in genes
    if gene in gene_to_idx
]


genes_missing = [
    gene
    for gene in genes
    if gene not in gene_to_idx
]


print(
    "\nGenes requested:",
    len(genes)
)

print(
    "Genes found:",
    len(genes_present)
)

print(
    "Genes missing:",
    len(genes_missing)
)


print("\nGenes found:")
print(genes_present)


if genes_missing:

    print("\nWarning: genes not found:")
    print(genes_missing)


if len(genes_present) == 0:
    raise ValueError(
        "None of the requested genes were found in "
        "adata.var['Gene_name']."
    )


# =========================================================
# 6. RECOVER RAW UMI COUNTS
# =========================================================
#
# Assumption established previously:
#
# adata.X = log1p(raw UMI counts)
#
# because:
#
# min nonzero X = log(2)
#
# and expm1(X) is integer-like.
#
# Therefore:
#
# raw UMI counts = expm1(adata.X)
#
# IMPORTANT:
#
# This is only valid if adata.X was generated directly
# from raw UMI counts using log1p, with no prior
# library-size normalization.
#

print(
    "\nRecovering raw UMI counts..."
)


if sparse.issparse(
    adata.X
):

    adata.X = adata.X.tocsr(
        copy=True
    )

    adata.X.data = np.rint(
        np.expm1(
            adata.X.data
        )
    ).astype(
        np.int32
    )

else:

    X_raw = np.rint(
        np.expm1(
            np.asarray(
                adata.X
            )
        )
    ).astype(
        np.int32
    )

    adata.X = sparse.csr_matrix(
        X_raw
    )


print(
    "Raw-count reconstruction complete."
)


# =========================================================
# 7. TOTAL LIBRARY SIZE PER NUCLEUS
# =========================================================
#
# IMPORTANT:
#
# This is calculated using ALL genes in the dataset,
# before restricting to candidate genes.
#
# For each nucleus:
#
# total_umi =
# sum of raw UMI counts across all genes
#

total_umi = np.asarray(
    adata.X.sum(
        axis=1
    )
).ravel()


adata.obs["total_umi"] = (
    total_umi
)


print(
    "\nUMIs per nucleus:"
)


print(
    pd.Series(
        total_umi
    ).describe(
        percentiles=[
            0.25,
            0.5,
            0.75
        ]
    )
)


# =========================================================
# 8. EXTRACT RAW COUNTS FOR CANDIDATE GENES
# =========================================================

gene_idx = [
    gene_to_idx[
        gene
    ]
    for gene in genes_present
]


X_gene = adata.X[
    :,
    gene_idx
]


print(
    "\nCandidate-gene matrix shape:",
    X_gene.shape
)


# Candidate gene set should be relatively small,
# so converting only this subset to dense is acceptable.

counts_df = pd.DataFrame(
    X_gene.toarray(),
    index=adata.obs_names,
    columns=genes_present
)


print(
    "Candidate count dataframe shape:",
    counts_df.shape
)


# =========================================================
# 9. ADD METADATA
# =========================================================

counts_df["sample_id"] = (
    adata.obs["sample_id"]
    .astype(str)
    .values
)


counts_df["origin"] = (
    adata.obs["origin"]
    .astype(str)
    .values
)


counts_df["gestational_week"] = (
    adata.obs["gestational_week"]
    .astype(str)
    .values
)


counts_df[
    "gestational_age_group"
] = (
    adata.obs[
        "gestational_age_group"
    ]
    .astype(str)
    .values
)


counts_df[
    celltype_col
] = (
    adata.obs[
        celltype_col
    ]
    .astype(str)
    .values
)


counts_df["total_umi"] = (
    total_umi
)


# =========================================================
# 10. CONVERT TO LONG FORMAT
# =========================================================
#
# One row now corresponds to:
#
# nucleus x candidate gene
#

long = counts_df.melt(

    id_vars=[
        "sample_id",
        "origin",
        "gestational_week",
        "gestational_age_group",
        celltype_col,
        "total_umi"
    ],

    value_vars=genes_present,

    var_name="gene",

    value_name="gene_umi"
)


print(
    "\nLong dataframe shape:",
    long.shape
)


print(
    "\nRows per gene:"
)


print(
    long[
        "gene"
    ].value_counts()
)


if len(long) == 0:

    raise ValueError(
        "Long dataframe is empty."
    )


# =========================================================
# 11. MARK NUCLEI EXPRESSING EACH GENE
# =========================================================
#
# Detection is defined as:
#
# raw gene UMI > 0
#

long[
    "detected"
] = (
    long[
        "gene_umi"
    ] > 0
)


# =========================================================
# 12. SAMPLE x CELL-TYPE PSEUDOBULK
# =========================================================
#
# Biological unit:
#
# sample x cell type
#
# For each candidate gene:
#
# gene_umi =
# total candidate-gene UMIs across nuclei
#
# library_umi =
# total UMIs across ALL genes across the same nuclei
#
# n_cells =
# number of nuclei contributing
#
# Gestational age is NOT included in the grouping.
# It remains sample metadata.
#
# This follows the same principle as the previous script,
# where each point represents an independent tissue sample
# rather than an individual nucleus.
# :contentReference[oaicite:0]{index=0}
#

pb = (
    long

    .groupby(
        [
            "sample_id",
            celltype_col,
            "gene"
        ],
        observed=True,
        sort=False
    )

    .agg(

        gene_umi=(
            "gene_umi",
            "sum"
        ),

        library_umi=(
            "total_umi",
            "sum"
        ),

        n_cells=(
            "gene_umi",
            "size"
        ),

        fraction_expressing=(
            "detected",
            lambda x:
            100 * x.mean()
        )
    )

    .reset_index()
)


print(
    "\nInitial pseudobulk shape:",
    pb.shape
)


if len(pb) == 0:

    raise ValueError(
        "Pseudobulk dataframe is empty."
    )


# =========================================================
# 13. ADD SAMPLE-LEVEL METADATA
# =========================================================

sample_meta = (
    adata.obs[
        [
            "sample_id",
            "origin",
            "gestational_week",
            "gestational_age_group"
        ]
    ]
    .copy()
)


sample_meta[
    "sample_id"
] = (
    sample_meta[
        "sample_id"
    ]
    .astype(str)
)


# Each sample should have a single value for
# these sample-level variables.
sample_meta = (
    sample_meta
    .drop_duplicates(
        "sample_id"
    )
)


pb = pb.merge(
    sample_meta,
    on="sample_id",
    how="left"
)


# =========================================================
# 14. PSEUDOBULK LIBRARY-SIZE NORMALIZATION
# =========================================================
#
# CP10K =
#
#       candidate-gene UMIs
# -------------------------------- x 10,000
# total UMIs from same pseudobulk
#
# The denominator contains ALL genes.
#
# This is the same normalization used in the earlier
# pseudobulk plotting script.
# :contentReference[oaicite:1]{index=1}
#

pb[
    "CP10K"
] = np.where(

    pb[
        "library_umi"
    ] > 0,

    (
        pb[
            "gene_umi"
        ]
        /
        pb[
            "library_umi"
        ]
        *
        10000
    ),

    np.nan
)


# =========================================================
# 15. LOG TRANSFORM
# =========================================================
#
# For visualization:
#
# log(1 + CP10K)
#

pb[
    "log1p_CP10K"
] = np.log1p(
    pb[
        "CP10K"
    ]
)


# =========================================================
# 16. CHECK NUCLEI PER PSEUDOBULK
# =========================================================

print(
    "\nNuclei per pseudobulk before filtering:"
)


print(
    pb[
        "n_cells"
    ].describe()
)


# Keep a copy if you want to inspect all pseudobulks
pb_all = pb.copy()


# =========================================================
# 17. FILTER SMALL PSEUDOBULKS
# =========================================================
#
# Avoid comparing, for example:
#
# sample A = 2 nuclei
# sample B = 500 nuclei
#

pb = pb[
    pb[
        "n_cells"
    ] >= MIN_CELLS
].copy()


print(
    f"\nPseudobulks with >= {MIN_CELLS} nuclei:",
    len(pb)
)


# =========================================================
# 18. ORDER OUTPUT COLUMNS
# =========================================================

output_columns = [

    "sample_id",

    "origin",

    "gestational_week",

    "gestational_age_group",

    celltype_col,

    "gene",

    "n_cells",

    "gene_umi",

    "library_umi",

    "CP10K",

    "log1p_CP10K",

    "fraction_expressing"
]


pb = pb[
    output_columns
]


# =========================================================
# 19. SORT OUTPUT
# =========================================================

pb = pb.sort_values(
    [
        "gene",
        celltype_col,
        "sample_id"
    ]
)


# =========================================================
# 20. WRITE OUTPUT TSV
# =========================================================

pb.to_csv(
    output_tsv,
    sep="\t",
    index=False
)


print(
    "\nSaved pseudobulk expression table to:",
    output_tsv
)


print(
    "\nFinal pseudobulk shape:",
    pb.shape
)


print("\nDone.")

# =========================================================
# 21. CREATE CELL-TYPE x GENE SUMMARY
# =========================================================
#
# One row per:
#
# gene x cell type
#
# Expression is summarized across independent
# sample x cell-type pseudobulks.
#

summary = (
    pb
    .groupby(
        [
            "gene",
            celltype_col
        ],
        observed=True
    )
    .agg(

        # Number of independent biological samples
        n_samples=(
            "sample_id",
            "nunique"
        ),

        # CP10K expression across samples
        median_CP10K=(
            "CP10K",
            "median"
        ),

        mean_CP10K=(
            "CP10K",
            "mean"
        ),

        # Log-normalized expression across samples
        median_log1p_CP10K=(
            "log1p_CP10K",
            "median"
        ),

        mean_log1p_CP10K=(
            "log1p_CP10K",
            "mean"
        ),

        # Percentage of nuclei expressing the gene
        mean_fraction_expressing=(
            "fraction_expressing",
            "mean"
        ),

        median_fraction_expressing=(
            "fraction_expressing",
            "median"
        ),

        # Typical number of nuclei contributing
        median_n_cells=(
            "n_cells",
            "median"
        )
    )
    .reset_index()
)


# =========================================================
# 22. SORT SUMMARY
# =========================================================

summary = summary.sort_values(
    [
        "gene",
        "median_CP10K"
    ],
    ascending=[
        True,
        False
    ]
)


# =========================================================
# 23. WRITE SUMMARY FILE
# =========================================================
#
# If main output is:
#
# results.tsv
#
# summary becomes:
#
# results_summary.tsv
#

if output_tsv.endswith(".tsv"):
    summary_tsv = (
        output_tsv[:-4]
        + "_summary.tsv"
    )
else:
    summary_tsv = (
        output_tsv
        + "_summary.tsv"
    )


summary.to_csv(
    summary_tsv,
    sep="\t",
    index=False
)


print(
    "\nSaved cell-type x gene summary to:",
    summary_tsv
)

print(
    "Summary shape:",
    summary.shape
)

print("\nDone.")
