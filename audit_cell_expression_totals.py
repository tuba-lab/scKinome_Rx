
from pathlib import Path

import scanpy as sc
import numpy as np
import pandas as pd
from scipy import sparse

ROOT = Path(__file__).resolve().parent
adata = sc.read_h5ad(ROOT / "data" / "paclitaxel.h5ad")

X = adata.X

# Calculate total stored expression per cell
if sparse.issparse(X):
    totals = np.asarray(X.sum(axis=1)).ravel()
else:
    totals = np.asarray(X.sum(axis=1)).ravel()

# Create an audit table
df = adata.obs[["cell_type", "response", "batch"]].copy()
df["total_expression"] = totals

print("\n========== TOTAL EXPRESSION PER CELL ==========")

print(df["total_expression"].describe())

print("\n========== TOTAL EXPRESSION BY CELL LINE ==========")

print(
    df.groupby("cell_type")["total_expression"]
    .describe()
    .round(2)
)

print("\n========== TOTAL EXPRESSION BY RESPONSE ==========")

print(
    df.groupby("response")["total_expression"]
    .describe()
    .round(2)
)

print("\n========== HIGHEST 10 CELLS ==========")

print(
    df.nlargest(10, "total_expression")
)

print("\n========== LOWEST 10 CELLS ==========")

print(
    df.nsmallest(10, "total_expression")
)

# Save results
output = ROOT / "results" / "paclitaxel_cell_expression_totals.csv"
output.parent.mkdir(exist_ok=True)

df.to_csv(output)

print("\nSaved:", output)
print("\n========== AUDIT COMPLETED ==========")
