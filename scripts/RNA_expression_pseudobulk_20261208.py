import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse
from pathlib import Path

#Purpose:calculating pseudobulk normalized expression
# current adata.X ->reverse log transformation (expm1()) -> Pseudobulk aggregation(Sum counts within each sample and cell type )
# -> Library-size normalization (CP10K using total counts across all genes) -> Log transformation (log(1 + CP10K)) -> Final publication boxplot (Normalized COL27A1 expression across maternal cell types)

# =========================================================
# PARAMETERS
# =========================================================

gene = "COL27A1"

input_file = (
    "/mnt/scratch/xiaoping/resource/"
    "snPlacenta/scPlacenta_host.h5ad"
)

outdir = Path("results/snPlacenta/RNAexpression")
outdir.mkdir(parents=True, exist_ok=True)

min_cells = 20

# =========================================================
# LOAD DATA
# =========================================================

adata = sc.read_h5ad(input_file)

print(adata)
print("First 50 nonzero values:", x[:50])
# if integers: 1,2,3,4,5..., then Raw count; 
# if 0.693,1.099, 1.368..., Possibly log1p-transformed integer counts
#expression matrix strongly appears to contain log1p-transformed raw counts, rather than library-size-normalized expression.

# =========================================================
# CHECK WHETHER X CONTAINS LOG1P RAW COUNTS
# =========================================================

x = adata.X.data

# Random subset to reduce memory usage
rng = np.random.default_rng(42)

idx = rng.choice(
    len(x),
    size=min(1000000, len(x)),
    replace=False
)

x_test = x[idx].astype(np.float64)

recovered = np.expm1(x_test)

integer_fraction = np.mean(
    np.isclose(
        recovered,
        np.rint(recovered),
        atol=1e-3,
        rtol=0
    )
)

print("Fraction of recovered integer counts:",
      integer_fraction)

if integer_fraction < 0.999:
    raise ValueError(
        "adata.X may not contain log1p-transformed "
        "raw counts. Check the original preprocessing."
    )

# =========================================================
# RECOVER RAW COUNTS
# =========================================================

counts = adata.X.copy()

counts.data = np.rint(
    np.expm1(counts.data)
).astype(np.int32)

counts = counts.tocsr()

print("Recovered count matrix:", counts.shape)

# =========================================================
# IDENTIFY CANDIDATE GENE
# =========================================================

gene_names = adata.var["Gene_name"].astype(str).values

gene_idx = np.where(gene_names == gene)[0]

if len(gene_idx) != 1:
    raise ValueError(
        f"Expected one entry for {gene}, "
        f"found {len(gene_idx)}"
    )

gene_idx = gene_idx[0]

# =========================================================
# EXTRACT GENE COUNTS AND TOTAL LIBRARY COUNTS
# =========================================================

gene_counts = counts[:, gene_idx].toarray().ravel()

total_counts = np.asarray(
    counts.sum(axis=1)
).ravel()

# =========================================================
# EXTRACT METADATA
# =========================================================

df = adata.obs[
    [
        "sample_id",
        "origin",
        "gestational_week",
        "gestational_age_group",
        "celltype_shortname",
        "celltype_fullname",
        "is_doublet"
    ]
].copy()

df["gene_counts"] = gene_counts
df["total_counts"] = total_counts
df["expressed"] = gene_counts > 0

# =========================================================
# CHECK CELLULAR ORIGIN
# =========================================================

print(
    pd.crosstab(
        df["celltype_shortname"],
        df["origin"]
    )
)

print("Doublet annotations:")
print(df["is_doublet"].value_counts())

# =========================================================
# QUALITY CONTROL
# =========================================================

df = df[
    df["origin"].isin(["Maternal", "Fetal"])
    & (df["total_counts"] > 0)
].copy()

# Remove doublets if annotated as Boolean values
if pd.api.types.is_bool_dtype(df["is_doublet"]):
    df = df[~df["is_doublet"]].copy()

# =========================================================
# CELL-LEVEL NORMALIZED EXPRESSION
# =========================================================

df["CP10K_cell"] = (
    df["gene_counts"] /
    df["total_counts"] * 10000
)

df["log1p_CP10K_cell"] = np.log1p(
    df["CP10K_cell"]
)

# =========================================================
# PSEUDOBULK AGGREGATION
# =========================================================

pb = (
    df.groupby(
        [
            "sample_id",
            "origin",
            "gestational_week",
            "gestational_age_group",
            "celltype_shortname",
            "celltype_fullname"
        ],
        observed=True
    )
    .agg(
        n_cells=("gene_counts", "size"),
        gene_counts=("gene_counts", "sum"),
        total_counts=("total_counts", "sum"),
        pct_expressing=("expressed", "mean"),
        mean_cell_expression=("log1p_CP10K_cell", "mean")
    )
    .reset_index()
)

pb["pct_expressing"] *= 100

# =========================================================
# PSEUDOBULK NORMALIZATION
# =========================================================

pb["CP10K"] = (
    pb["gene_counts"] /
    pb["total_counts"] * 10000
)

pb["log1p_CP10K"] = np.log1p(pb["CP10K"])

pb["gene"] = gene

# =========================================================
# FILTER SAMPLE-CELL-TYPE COMBINATIONS
# =========================================================

pb = pb[
    (pb["n_cells"] >= min_cells)
    & (pb["total_counts"] > 0)
].copy()

# =========================================================
# SAVE RESULTS
# =========================================================

pb.to_csv(
    outdir / f"{gene}_expression_pseudobulk.tsv",
    sep="\t",
    index=False
)

print(pb.head())

print("Pseudobulk observations:", len(pb))

print("Saved pseudobulk expression results")
