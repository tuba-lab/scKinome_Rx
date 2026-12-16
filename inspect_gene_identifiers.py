
from pathlib import Path
import scanpy as sc
import pandas as pd

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"

prepared = sc.read_h5ad(
    DATA / "GSE163836_prepared.h5ad",
    backed="r"
)

integrated = sc.read_h5ad(
    DATA / "paclitaxel.h5ad",
    backed="r"
)

prepared_genes = set(prepared.var_names.astype(str))
integrated_genes = set(integrated.var_names.astype(str))

shared = sorted(prepared_genes & integrated_genes)
only_prepared = sorted(prepared_genes - integrated_genes)
only_integrated = sorted(integrated_genes - prepared_genes)

print("\n========== PREPARED DATASET GENES ==========")
print("First 30 gene IDs:")
print(list(prepared.var_names[:30]))

print("\n========== INTEGRATED DATASET GENES ==========")
print("First 30 gene IDs:")
print(list(integrated.var_names[:30]))

print("\n========== SHARED GENES ==========")
print("Count:", len(shared))
print(shared)

print("\n========== INTEGRATED-ONLY GENES ==========")
print("Count:", len(only_integrated))
print(only_integrated[:50])

print("\n========== PREPARED-ONLY GENES ==========")
print("Count:", len(only_prepared))
print(only_prepared[:50])

# Save examples for inspection
output = ROOT / "results" / "gene_identifier_examples.csv"

rows = (
    [{"gene_id": g, "dataset": "shared"} for g in shared]
    + [{"gene_id": g, "dataset": "integrated_only"} for g in only_integrated[:100]]
    + [{"gene_id": g, "dataset": "prepared_only"} for g in only_prepared[:100]]
)

pd.DataFrame(rows).to_csv(output, index=False)

print("\nSaved:", output)

prepared.file.close()
integrated.file.close()

print("\n========== INSPECTION COMPLETED ==========")
