
import scanpy as sc
import pandas as pd

adata = sc.read_h5ad("data/GSE163836_prepared.h5ad")

print("\n========== CELL ID PREFIXES ==========")

cell_ids = adata.obs_names.to_series()

adata.obs["sample_prefix"] = (
    cell_ids.str.extract(r"^(sample_[^_]+)_", expand=False)
)

print(adata.obs.groupby(
    ["group", "sample_prefix"],
    observed=True
).size().to_string())

print("\n========== SAMPLE PREFIX COUNTS ==========")

print(
    adata.obs["sample_prefix"]
    .value_counts(dropna=False)
    .to_string()
)

print("\n========== CELL ID EXAMPLES BY GROUP ==========")

for group in adata.obs["group"].unique():
    print(f"\n{group}:")
    print(
        adata.obs_names[adata.obs["group"] == group][:10].tolist()
    )

print("\n========== ORIGINAL COUNTS LAYER ==========")
print("Layer shape:", adata.layers["original_counts"].shape)

print("\nInspection completed.")
