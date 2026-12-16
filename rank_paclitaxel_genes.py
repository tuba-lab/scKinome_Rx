
import scanpy as sc
import pandas as pd
from pathlib import Path

adata = sc.read_h5ad("data/GSE163836_normalized.h5ad")

# Keep only the parental and resistant FCIBC02 groups
subset = adata[
    adata.obs["group"].isin(["FCIBC02", "FCIBC02PR"])
].copy()

# Set the group order explicitly
subset.obs["group"] = pd.Categorical(
    subset.obs["group"],
    categories=["FCIBC02", "FCIBC02PR"]
)

# Descriptive ranking using Scanpy's Wilcoxon test.
# Cell-level p-values are exploratory because independent biological
# replicates are not established in the available metadata.
sc.tl.rank_genes_groups(
    subset,
    groupby="group",
    groups=["FCIBC02PR"],
    reference="FCIBC02",
    method="wilcoxon",
    use_raw=False
)

results = sc.get.rank_genes_groups_df(
    subset,
    group="FCIBC02PR"
)

Path("results").mkdir(exist_ok=True)
results.to_csv(
    "results/FCIBC02PR_vs_FCIBC02_all_genes.csv",
    index=False
)

print("Top 20 genes by the exploratory ranking:")
print(
    results[
        ["names", "logfoldchanges", "pvals_adj"]
    ].head(20).to_string(index=False)
)

print("\nSaved: results/FCIBC02PR_vs_FCIBC02_all_genes.csv")
