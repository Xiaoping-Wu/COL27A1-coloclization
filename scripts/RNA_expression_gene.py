import numpy as np
import pandas as pd
from scipy import sparse
import scanpy as sc



gene = "COL27A1"
adata = sc.read_h5ad("/mnt/scratch/xiaoping/resource/snPlacenta/scPlacenta_host.h5ad")


gene_names = adata.var["Gene_name"].astype(str).values

if gene not in gene_names:
    raise ValueError(f"{gene} not found")

gene_idx = np.where(gene_names == gene)[0][0]

x = adata.X[:, gene_idx]

if sparse.issparse(x):
    expr = x.toarray().ravel()
else:
    expr = np.asarray(x).ravel()

df = adata.obs[
    [
        "sample_id",
        "origin",
        "gestational_week",
        "gestational_age_group",
        "celltype_shortname"
    ]
].copy()

df["expression"] = expr
df["expressed"] = expr > 0


sample_expr = (
    df
    .groupby(
        [
            "sample_id",
            "origin",
            "gestational_week",
            "gestational_age_group",
            "celltype_shortname"
        ],
        observed=True
    )
    .agg(
        n_cells=("expression", "size"),
        mean_expression=("expression", "mean"),
        pct_expressing=("expressed", "mean")
    )
    .reset_index()
)

sample_expr["pct_expressing"] *= 100

sample_expr.to_csv(
    f"results/snPlacenta/RNAexpression/{gene}_sample_celltype.tsv",
    sep="\t",
    index=False
)
