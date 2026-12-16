
import scanpy as sc

adata = sc.read_h5ad("data/palbociclib.h5ad")

print("Dataset metadata:")
print(adata.uns.keys())

print("\nGene annotation columns:")
print(adata.var.columns.tolist())

print("\nCell metadata preview:")
print(adata.obs.head(10).to_string())

print("\nAvailable batch labels:")
print(adata.obs["batch"].value_counts(dropna=False))

print("\nExpression layers:")
print(list(adata.layers.keys()))

print("\nRaw data available:", adata.raw is not None)

if adata.raw is not None:
    print("Raw matrix shape:", adata.raw.shape)
