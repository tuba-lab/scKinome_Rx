
from pathlib import Path
import scanpy as sc

BASE_DIR = Path(__file__).resolve().parent
DATA_DIR = BASE_DIR / "data"

datasets = {
    "Paclitaxel": DATA_DIR / "paclitaxel.h5ad",
    "Palbociclib": DATA_DIR / "palbociclib.h5ad",
}

for name, path in datasets.items():
    print("\n" + "=" * 60)
    print(name.upper())
    print("=" * 60)

    adata = sc.read_h5ad(path)

    print("\nDataset-level metadata:")
    print(adata.uns)

    print("\nCell metadata columns:")
    print(adata.obs.columns.tolist())

    for col in adata.obs.columns:
        values = adata.obs[col].dropna().unique()

        if len(values) <= 30:
            print(f"\n{col}:")
            print(adata.obs[col].value_counts(dropna=False).to_string())

    print("\nGene expression layers:")
    print(list(adata.layers.keys()))

print("\nMetadata inspection complete.")
