import scanpy as sc
import pandas as pd

adata = sc.read_h5ad("data/paclitaxel.h5ad", backed="r")

print("Available metadata columns:")
print(adata.obs.columns.tolist())

for col in ["cell_type", "batch", "response"]:
    print(f"\n{col} values:")
    print(adata.obs[col].value_counts(dropna=False).to_string())

print("\nCell IDs and metadata examples:")
print(adata.obs.head(10).to_string())

adata.file.close()
