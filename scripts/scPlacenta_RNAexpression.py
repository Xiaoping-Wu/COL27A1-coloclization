#!/usr/bin/env python3

import sys
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse

input_tsv = "/mnt/scratch/xiaoping/resource/snPlacenta/scPlacenta_host.h5ad"
output_celltype = "results/snPlacenta/RNAexpression/COL27A1_expression_by_celltype.tsv"
output_GA = "results/snPlacenta/RNAexpression/COL27A1_gene_expression_by_GA.tsv"
output_GW = "results/snPlacenta/RNAexpression/COL27A1_gene_expression_by_GW.tsv"
gene_list = ["COL27A1"]

adata = sc.read_h5ad(input_tsv)

print(adata)
# AnnData object with n_obs × n_vars = 191735 × 32981                                                                                                             
#     obs: 'origin', 'is_doublet', 'sample_id', 'gestational_week', 'gestational_age_group', 'celltype_fullname', 'celltype_shortname', 'fetal_sex', 'major_class', 'major_class_fullname', 'minor_class', 'minor_class_fullname'                                                                                                 
#     var: 'Gene_name'                                                                                                                                            
#     uns: 'celltype_fullname_colors', 'celltype_shortname_colors', 'minor_class_colors', 'minor_class_fullname_colors'                                           
#     obsm: 'X_umap', 'X_umap.atac'                                                                                                                               


#gene_list = pd.read_csv(gene_list,sep="\t")
# genes = pd.concat([
#     gene_list["nearest_gene"],
#     gene_list["top_nearest_gene"]
# ]).dropna().unique().tolist()

genes = gene_list
gene_names = adata.var["Gene_name"].astype(str)



genes_present = [
    gene for gene in genes
    if gene in set(gene_names)
]

genes_missing = [
    gene for gene in genes
    if gene not in set(gene_names)
]

print("\nGenes found:")
print(genes_present)

print("\nGenes not found:")
print(genes_missing)

# expression matrix
X = adata.X

gene_to_idx = {
    gene: idx
    for idx, gene in enumerate(gene_names)
}



## RNA expression by cell type
## Is FUT1/JUND/WT1/etc. mainly expressed in EVT, VCT, endothelial cells, decidual cells, immune cells, etc., and is that population maternal or fetal?
results = []
for gene in genes_present:
    gene_idx = gene_to_idx[gene]
    x = X[:, gene_idx]
    if sparse.issparse(x):
        expression = x.toarray().ravel()
    else:
        expression = np.asarray(x).ravel()
    df = adata.obs[
        [
            "origin",
            "sample_id",
            "celltype_shortname"
        ]
    ].copy()
    df["gene"] = gene
    df["expression"] = expression
    df["expressed"] = expression > 0
    summary = (
        df
        .groupby(
            [
                "origin",
                "celltype_shortname",
                "gene"
            ],
            observed=True
        )
        .agg(
            n_cells=("expression", "size"),
            n_samples=("sample_id", "nunique"),
            mean_expression=("expression", "mean"),
            fraction_expressing=("expression", lambda x: (x > 0).mean() * 100),
            pct_expressing=("expressed", "mean")
        )
        .reset_index()
        .sort_values(["gene", "mean_expression"], ascending=[True, False])
    )
    summary["pct_expressing"] *= 100
    results.append(summary)


expr_summary = pd.concat(
    results,
    ignore_index=True
)

expr_summary.to_csv(
    output_celltype,
    sep="\t",
    index=False
)


## RNA expression by gestational_age_group
## In the cell types where FUT1/JUND/WT1/etc. is expressed, is it primarily early-, mid-, or late-pregnancy expression?
results_GA = []
for gene in genes_present:
    gene_idx = gene_to_idx[gene]
    x = X[:, gene_idx]
    if sparse.issparse(x):
        expression = x.toarray().ravel()
    else:
        expression = np.asarray(x).ravel()
    df = adata.obs[
        [
            "origin",
            "sample_id",
            "gestational_age_group",
            "celltype_shortname"
        ]
    ].copy()
    df["gene"] = gene
    df["expression"] = expression
    df["expressed"] = expression > 0
    summary = (
        df
        .groupby(
            [
                "origin",
                "celltype_shortname",
                "gestational_age_group",
                "gene"
            ],
            observed=True
        )
        .agg(
            n_cells=("expression", "size"),
            n_samples=("sample_id", "nunique"),
            mean_expression=("expression", "mean"),
            fraction_expressing=("expression", lambda x: (x > 0).mean() * 100),
            pct_expressing=("expressed", "mean")
        )
        .reset_index()
        .sort_values(["gene", "mean_expression"], ascending=[True, False])
    )
    summary["pct_expressing"] *= 100
    results_GA.append(summary)


expr_summary_GA = pd.concat(
    results_GA,
    ignore_index=True
)

expr_summary_GA.to_csv(
    output_GA,
    sep="\t",
    index=False
)



## RNA expression by gestational_week
## After identifying interesting gene × cell type combinations should go down to: How does JUND expression in fetal EVT change across gestation?
results_GW = []
for gene in genes_present:
    gene_idx = gene_to_idx[gene]
    x = X[:, gene_idx]
    if sparse.issparse(x):
        expression = x.toarray().ravel()
    else:
        expression = np.asarray(x).ravel()
    df = adata.obs[
        [
            "origin",
            "sample_id",
            "gestational_week",
            "celltype_shortname"
        ]
    ].copy()
    df["gene"] = gene
    df["expression"] = expression
    df["expressed"] = expression > 0
    summary = (
        df
        .groupby(
            [
                "origin",
                "celltype_shortname",
                "gestational_week",
                "gene"
            ],
            observed=True
        )
        .agg(
            n_cells=("expression", "size"),
            n_samples=("sample_id", "nunique"),
            mean_expression=("expression", "mean"),
            fraction_expressing=("expression", lambda x: (x > 0).mean() * 100),
            pct_expressing=("expressed", "mean")
        )
        .reset_index()
        .sort_values(["gene", "mean_expression"], ascending=[True, False])
    )
    summary["pct_expressing"] *= 100
    results_GW.append(summary)


expr_summary_GW = pd.concat(
    results_GW,
    ignore_index=True
)

expr_summary_GW.to_csv(
    output_GW,
    sep="\t",
    index=False
)


