
import scanpy as sc

adata = sc.read_h5ad("data/GSE163836_normalized.h5ad")

print("Dataset shape:", adata.shape)
print("\nGroup counts:")
print(adata.obs["group"].value_counts(dropna=False))

print("\nGroup labels and sample IDs:")
print(adata.obs[["group"]].head(10).to_string())

print("\nAvailable gene names (first 20):")
print(adata.var_names[:20].tolist())
