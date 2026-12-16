import scanpy as sc
from pathlib import Path

files = [
    "data/paclitaxel.h5ad",
    "data/palbociclib_batch1_audit.h5ad",
    "data/GSE163836_prepared.h5ad",
]

for filename in files:
    print("\n" + "=" * 65)
    print(filename)

    adata = sc.read_h5ad(filename, backed="r")
    print("Shape:", adata.shape)
    print("Metadata columns:", list(adata.obs.columns))

    for col in ["response", "drug", "cell_type", "group", "batch"]:
        if col in adata.obs.columns:
            print(f"\n{col}:")
            print(adata.obs[col].value_counts(dropna=False).to_string())

    adata.file.close()
