
from pathlib import Path

import scanpy as sc

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"

input_file = DATA / "GSE163836_prepared.h5ad"
output_file = DATA / "GSE163836_normalized.h5ad"

adata = sc.read_h5ad(input_file)

# Preserve the original counts in a separate layer.
adata.X = adata.layers["original_counts"].copy()

# Normalize each cell to a common total and log-transform.
sc.pp.normalize_total(adata, target_sum=10_000)
sc.pp.log1p(adata)

# Save the normalized data as a separate file.
adata.write_h5ad(output_file)

print("Normalization completed.")
print("Shape:", adata.shape)
print("Original counts preserved:", "original_counts" in adata.layers)
print("Saved:", output_file)
print("\nExample normalized expression values:")
print(adata.X[:5, :5].toarray())
