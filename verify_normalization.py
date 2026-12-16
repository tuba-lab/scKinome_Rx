
from pathlib import Path

import numpy as np
import scanpy as sc
from scipy import sparse

ROOT = Path(__file__).resolve().parent
adata = sc.read_h5ad(ROOT / "data" / "GSE163836_normalized.h5ad")

X = adata.X

if sparse.issparse(X):
    values = X.data
    total_per_cell = np.asarray(X.sum(axis=1)).ravel()
else:
    values = X.ravel()
    total_per_cell = X.sum(axis=1)

print("Shape:", adata.shape)
print("Nonzero normalized values:", np.count_nonzero(values))
print("Minimum nonzero value:", values.min() if len(values) else None)
print("Maximum normalized value:", values.max() if len(values) else None)
print("Median normalized total per cell:", np.median(total_per_cell))
print("Original counts preserved:", "original_counts" in adata.layers)
print("Groups:")
print(adata.obs["group"].value_counts())
