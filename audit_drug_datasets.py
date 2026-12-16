
from pathlib import Path
import scanpy as sc

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"

pac = sc.read_h5ad(DATA / "paclitaxel.h5ad")
pal = sc.read_h5ad(DATA / "palbociclib.h5ad")

for name, adata in [
    ("Paclitaxel", pac),
    ("Palbociclib", pal),
]:
    print(f"\n{'=' * 40}")
    print(name)
    print("Shape (cells x genes):", adata.shape)
    print("\nMetadata columns:")
    print(list(adata.obs.columns))

    for col in ["response", "drug", "cell_type", "batch"]:
        if col in adata.obs.columns:
            print(f"\n{col} counts:")
            print(adata.obs[col].value_counts(dropna=False))

# Compare cell identifiers.
shared = set(pac.obs_names) & set(pal.obs_names)

print("\n" + "=" * 40)
print("SHARED CELL AUDIT")
print("Paclitaxel cells:", pac.n_obs)
print("Palbociclib cells:", pal.n_obs)
print("Shared cell IDs:", len(shared))

if shared:
    print("Shared IDs are not independent observations.")

print("\nAudit complete.")
