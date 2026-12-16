
import scanpy as sc
import numpy as np
import pandas as pd

adata = sc.read_h5ad("data/palbociclib.h5ad")

X = adata.X
if hasattr(X, "toarray"):
    X = X.toarray()

print("Matrix shape:", X.shape)
print("Minimum:", np.min(X))
print("Maximum:", np.max(X))
print("Median:", np.median(X))
print("99th percentile:", np.percentile(X, 99))
print("99.9th percentile:", np.percentile(X, 99.9))

# Total counts per cell
library_sizes = X.sum(axis=1)

print("\nTotal counts per cell:")
print(pd.Series(library_sizes).describe())

print("\nMedian total counts by drug:")
print(
    pd.DataFrame({
        "drug": adata.obs["drug"].values,
        "total_counts": library_sizes
    }).groupby("drug")["total_counts"].median()
)

# Check whether values are mostly integers
sample = X[:100, :100]
print("\nFraction of sampled values close to integers:",
      np.mean(np.isclose(sample, np.round(sample))))
