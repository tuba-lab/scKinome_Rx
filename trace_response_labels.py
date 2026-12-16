
from pathlib import Path
import scanpy as sc

BASE = Path(__file__).resolve().parent
DATA = BASE / "data"

for name in ["paclitaxel", "palbociclib"]:
    path = DATA / f"{name}.h5ad"
    adata = sc.read_h5ad(path)

    print("\n" + "=" * 60)
    print(name.upper())
    print("=" * 60)

    print("\nDataset-level metadata:")
    for key, value in adata.uns.items():
        print(f"{key}: {str(value)[:1000]}")

    print("\nGene annotation columns:")
    print(list(adata.var.columns))

    print("\nCell metadata:")
    print(adata.obs.head(10).to_string())

    print("\nResponse values:")
    if "response" in adata.obs.columns:
        for value in sorted(adata.obs["response"].dropna().unique()):
            print(f"Response {value}:")
            print(
                adata.obs.loc[
                    adata.obs["response"] == value
                ].head(3).to_string()
            )
