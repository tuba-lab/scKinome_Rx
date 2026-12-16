
import scanpy as sc

adata = sc.read_h5ad("data/palbociclib.h5ad")

print("First 40 gene identifiers:")
print(adata.var_names[:40].tolist())

print("\nGene metadata columns:")
print(adata.var.columns.tolist())

print("\nFirst 10 rows of gene metadata:")
print(adata.var.head(10).to_string())

print("\nCell metadata:")
print(adata.obs.head(3).to_string())

