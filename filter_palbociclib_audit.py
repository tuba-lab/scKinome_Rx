
from pathlib import Path
import scanpy as sc
import pandas as pd

root = Path(__file__).resolve().parent
input_file = root / "data" / "palbociclib.h5ad"
output_file = root / "data" / "palbociclib_batch1_audit.h5ad"
audit_file = root / "results" / "palbociclib_batch_audit.csv"

adata = sc.read_h5ad(input_file)

# Keep the 1,754 batch1 cells for exploratory analysis.
# This does NOT establish that their response labels are correct.
keep = adata.obs["batch"].astype(str).eq("batch1")
filtered = adata[keep].copy()

# Record what was retained and excluded.
audit = (
    adata.obs.groupby(["batch", "drug", "response"], observed=True)
    .size()
    .reset_index(name="cell_count")
)

audit.to_csv(audit_file, index=False)
filtered.write_h5ad(output_file)

print("Original cells:", adata.n_obs)
print("Batch1 cells retained:", filtered.n_obs)
print("Cells excluded from this analysis copy:", adata.n_obs - filtered.n_obs)
print("Filtered file:", output_file)
print("Audit file:", audit_file)
print("\nRetained groups:")
print(filtered.obs.groupby(["drug", "response"], observed=True).size())
