
from pathlib import Path
import scanpy as sc
import pandas as pd

BASE = Path(__file__).resolve().parent
DATA = BASE / "data"
RESULTS = BASE / "results"
RESULTS.mkdir(exist_ok=True)

pac = sc.read_h5ad(DATA / "paclitaxel.h5ad")
pal = sc.read_h5ad(DATA / "palbociclib.h5ad")

shared = pac.obs_names.intersection(pal.obs_names)

print("Shared cell IDs:", len(shared))

print("\nPaclitaxel labels for shared cells:")
print(pac.obs.loc[shared].value_counts())

print("\nPalbociclib labels for shared cells:")
print(pal.obs.loc[shared].value_counts())

print("\nShared-cell metadata comparison:")
comparison = pd.concat(
    [
        pac.obs.loc[shared].add_prefix("pac_"),
        pal.obs.loc[shared].add_prefix("pal_"),
    ],
    axis=1,
)
comparison.index.name = "cell_id"
comparison.to_csv(RESULTS / "shared_cell_metadata.csv")

common_genes = pac.var_names.intersection(pal.var_names)
print("\nShared gene identifiers:", len(common_genes))
print("Paclitaxel total genes:", pac.n_vars)
print("Palbociclib total genes:", pal.n_vars)

print("\nSaved: results/shared_cell_metadata.csv")


