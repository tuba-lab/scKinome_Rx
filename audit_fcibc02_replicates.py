
import scanpy as sc

adata = sc.read_h5ad("data/GSE163836_prepared.h5ad")

print("Dataset shape:", adata.shape)
print("\nAvailable observation columns:")
print(adata.obs.columns.tolist())

for col in adata.obs.columns:
    values = adata.obs[col]
    print(f"\n--- {col} ---")
    print("Unique values:", values.nunique(dropna=False))
    if values.nunique(dropna=False) <= 30:
        print(values.value_counts(dropna=False).to_string())

print("\nSample-ID distribution for FCIBC02 groups:")
if "group" in adata.obs.columns:
    subset = adata.obs[
        adata.obs["group"].isin(["FCIBC02", "FCIBC02PR"])
    ]

    for col in adata.obs.columns:
        if "sample" in col.lower() or "orig" in col.lower():
            print(f"\nColumn: {col}")
            print(
                subset.groupby(["group", col], observed=False)
                .size()
                .to_string()
            )
