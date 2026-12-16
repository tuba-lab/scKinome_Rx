
import scanpy as sc
import pandas as pd

adata = sc.read_h5ad("data/palbociclib.h5ad")

print("Dataset shape:", adata.shape)
print("\nMetadata columns:")
print(adata.obs.columns.tolist())

for col in ["drug", "response", "batch"]:
    if col in adata.obs.columns:
        print(f"\n{col} counts:")
        print(adata.obs[col].value_counts(dropna=False))

if "drug" in adata.obs.columns and "response" in adata.obs.columns:
    print("\nDrug by response:")
    print(pd.crosstab(
        adata.obs["drug"],
        adata.obs["response"],
        dropna=False
    ))

print("\nFirst five cell IDs:")
print(adata.obs_names[:5].tolist())
