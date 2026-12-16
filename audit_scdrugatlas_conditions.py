
import scanpy as sc
import pandas as pd
from pathlib import Path

Path("results").mkdir(exist_ok=True)

# Original GSE131984 metadata
meta = pd.read_csv(
    "data/GSE131984_scRNA_metadata.txt",
    sep=None,
    engine="python"
)

print("ORIGINAL GSE131984 CONDITIONS")
print(meta["orig.ident"].value_counts().to_string())

# Inspect both downloaded matrices
for filename in ["paclitaxel.h5ad", "palbociclib.h5ad"]:
    path = Path("data") / filename
    adata = sc.read_h5ad(path)

    print("\n" + "=" * 60)
    print("FILE:", filename)
    print("Shape:", adata.shape)
    print("Observation columns:", adata.obs.columns.tolist())

    for col in ["drug", "response", "batch"]:
        if col in adata.obs.columns:
            print(f"\n{col} counts:")
            print(adata.obs[col].value_counts(dropna=False).to_string())

    print("\nFirst 10 cell IDs:")
    print(adata.obs_names[:10].tolist())

    print("\nFirst 10 metadata rows:")
    print(adata.obs.head(10).to_string())

# Save the original condition counts
counts = meta["orig.ident"].value_counts().rename_axis(
    "original_condition"
).reset_index(name="cell_count")

counts.to_csv(
    "results/GSE131984_condition_counts.csv",
    index=False
)

print("\nSaved: results/GSE131984_condition_counts.csv")
