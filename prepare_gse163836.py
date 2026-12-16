
from pathlib import Path

import anndata as ad
import pandas as pd
import scanpy as sc
from scipy.io import mmread

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"
RESULTS = ROOT / "results"
RESULTS.mkdir(exist_ok=True)

# Load the sparse expression matrix: genes x cells
matrix = mmread(
    DATA / "GSE163836_expression_matrix.mtx"
).tocsr()

genes = pd.read_csv(
    DATA / "GSE163836_gene_names.txt", header=None
)[0].astype(str).to_numpy()

cells = pd.read_csv(
    DATA / "GSE163836_cell_ids.txt", header=None
)[0].astype(str).to_numpy()

groups = pd.read_csv(
    DATA / "GSE163836_cell_groups.txt", header=None
)[0].astype(str).to_numpy()

# AnnData expects cells x genes, so transpose the sparse matrix.
adata = ad.AnnData(
    X=matrix.T.tocsr(),
    obs=pd.DataFrame(
        {"group": groups},
        index=cells
    ),
    var=pd.DataFrame(index=genes),
)

# Record that the input values are the original stored counts.
adata.layers["original_counts"] = adata.X.copy()

# Calculate basic quality-control metrics.
adata.var["mt"] = adata.var_names.str.startswith("MT-")
sc.pp.calculate_qc_metrics(
    adata,
    qc_vars=["mt"],
    percent_top=None,
    log1p=False,
    inplace=True,
)

# Save the prepared object.
output = DATA / "GSE163836_prepared.h5ad"
adata.write_h5ad(output)

print("AnnData preparation completed.")
print("Shape (cells x genes):", adata.shape)
print("\nGroups:")
print(adata.obs["group"].value_counts())
print("\nQC summary:")
print(
    adata.obs[
        ["total_counts", "n_genes_by_counts", "pct_counts_mt"]
    ].groupby(adata.obs["group"]).median().round(2)
)
print("\nSaved:", output)
