
from pathlib import Path

import scanpy as sc
import numpy as np
from scipy import sparse

# --------------------------------------------------
# 1. LOAD PACLITAXEL DATASET
# --------------------------------------------------

ROOT = Path(__file__).resolve().parent
file_path = ROOT / "data" / "paclitaxel.h5ad"

print("\n========== LOADING DATASET ==========")
print("File:", file_path)

adata = sc.read_h5ad(file_path)

# --------------------------------------------------
# 2. BASIC DATASET DETAILS
# --------------------------------------------------

print("\n========== PACLITAXEL FILE DETAILS ==========")
print("Shape:", adata.shape)
print("Number of cells:", adata.n_obs)
print("Number of genes:", adata.n_vars)

# --------------------------------------------------
# 3. OBSERVATION METADATA
# --------------------------------------------------

print("\n========== OBSERVATION COLUMNS ==========")
print(adata.obs.columns.tolist())

print("\n========== OBSERVATION METADATA SAMPLE ==========")
print(adata.obs.head())

print("\n========== OBSERVATION METADATA SUMMARY ==========")

for column in adata.obs.columns:
    print(f"\n{column}:")
    print(adata.obs[column].value_counts(dropna=False))

# --------------------------------------------------
# 4. GENE METADATA
# --------------------------------------------------

print("\n========== VARIABLE COLUMNS ==========")
print(adata.var.columns.tolist())

print("\n========== VARIABLE METADATA SAMPLE ==========")
print(adata.var.head())

print("\n========== FIRST 20 GENE IDENTIFIERS ==========")
print(adata.var_names[:20].tolist())

# --------------------------------------------------
# 5. LAYERS AND PROCESSING METADATA
# --------------------------------------------------

print("\n========== LAYERS ==========")
print(list(adata.layers.keys()))

print("\n========== UNS METADATA KEYS ==========")
print(list(adata.uns.keys()))

print("\n========== OBSM KEYS ==========")
print(list(adata.obsm.keys()))

print("\n========== VARM KEYS ==========")
print(list(adata.varm.keys()))

print("\n========== OBSP KEYS ==========")
print(list(adata.obsp.keys()))

# --------------------------------------------------
# 6. EXPRESSION VALUE AUDIT
# --------------------------------------------------

print("\n========== EXPRESSION VALUE AUDIT ==========")

X = adata.X

if sparse.issparse(X):
    values = X.data
else:
    values = np.asarray(X).ravel()

if values.size == 0:
    print("No stored expression values found.")
else:
    print("Minimum:", float(values.min()))
    print("Maximum:", float(values.max()))
    print("Mean:", float(values.mean()))
    print("Median:", float(np.median(values)))

    print("Non-zero values:", int(np.count_nonzero(values)))
    print("Negative values:", int(np.sum(values < 0)))

    print("\nFirst 20 stored values:")
    print(values[:20])

    print("\nPercentage of zero values:")

    total_values = adata.n_obs * adata.n_vars
    nonzero_values = int(np.count_nonzero(values))
    zero_values = total_values - nonzero_values

    print(
        round((zero_values / total_values) * 100, 2),
        "%"
    )

# --------------------------------------------------
# 7. CHECK FOR RAW COUNTS LAYER
# --------------------------------------------------

print("\n========== RAW COUNTS CHECK ==========")

if "original_counts" in adata.layers:
    print("Original counts layer is available.")
else:
    print("No original_counts layer found.")

if "counts" in adata.layers:
    print("A counts layer is available.")
else:
    print("No counts layer found.")

# --------------------------------------------------
# 8. FINAL DATASET DESCRIPTION
# --------------------------------------------------

print("\n========== FINAL ANNData DESCRIPTION ==========")
print(adata)

print("\n========== INSPECTION COMPLETED ==========")
