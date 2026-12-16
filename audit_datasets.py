
from pathlib import Path
import pandas as pd
import scanpy as sc

BASE = Path(__file__).resolve().parent
DATA = BASE / "data"
RESULTS = BASE / "results"
RESULTS.mkdir(exist_ok=True)

files = {
    "paclitaxel": DATA / "paclitaxel.h5ad",
    "palbociclib": DATA / "palbociclib.h5ad",
}

for name, path in files.items():
    print(f"\n{'=' * 50}")
    print(name.upper())
    print("=" * 50)

    adata = sc.read_h5ad(path)

    print("Cells:", adata.n_obs)
    print("Genes:", adata.n_vars)
    print("Metadata columns:", list(adata.obs.columns))

    # Save a clean copy of the cell metadata
    meta = adata.obs.copy()
    meta.index.name = "cell_id"
    meta.to_csv(RESULTS / f"{name}_metadata_audit.csv")

    # Summarize response labels against available metadata
    if "response" in meta.columns:
        print("\nResponse counts:")
        print(meta["response"].value_counts(dropna=False))

        for col in ["drug", "cell_type", "batch"]:
            if col in meta.columns:
                print(f"\nResponse by {col}:")
                print(pd.crosstab(
                    meta[col], meta["response"], dropna=False
                ))

    # Record cell IDs so we can compare datasets later
    pd.Series(adata.obs_names, name="cell_id").to_csv(
        RESULTS / f"{name}_cell_ids.csv", index=False
    )

print("\nAudit complete. Check the results folder.")
