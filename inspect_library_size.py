
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.io import mmread

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"

matrix = mmread(
    DATA / "GSE163836_expression_matrix.mtx"
).tocsr()

genes = pd.read_csv(
    DATA / "GSE163836_gene_names.txt", header=None
)[0].astype(str)

groups = pd.read_csv(
    DATA / "GSE163836_cell_groups.txt", header=None
)[0].astype(str)

# Total counts per cell.
total_counts = np.asarray(matrix.sum(axis=0)).ravel()

# Mitochondrial counts per cell.
mt_mask = genes.str.startswith("MT-").to_numpy()
mt_counts = np.asarray(matrix[mt_mask, :].sum(axis=0)).ravel()

mt_percent = np.divide(
    mt_counts * 100,
    total_counts,
    out=np.zeros_like(mt_counts, dtype=float),
    where=total_counts > 0,
)

df = pd.DataFrame({
    "group": groups,
    "total_counts": total_counts,
    "mt_percent": mt_percent,
})

print("Library size and mitochondrial fraction by group:")
print(df.groupby("group")[["total_counts", "mt_percent"]].agg(
    ["median", "mean"]
).round(2))

print("\nCell count check:")
print(df["group"].value_counts())
