
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.io import mmread

ROOT = Path(__file__).resolve().parent
if not (ROOT / "data").exists():
    ROOT = ROOT.parent

DATA = ROOT / "data"
RESULTS = ROOT / "results"
RESULTS.mkdir(exist_ok=True)

matrix = mmread(DATA / "GSE163836_expression_matrix.mtx").tocsr()
genes = pd.read_csv(
    DATA / "GSE163836_gene_names.txt", header=None
)[0].astype(str).to_numpy()
cells = pd.read_csv(
    DATA / "GSE163836_cell_ids.txt", header=None
)[0].astype(str).to_numpy()
groups = pd.read_csv(
    DATA / "GSE163836_cell_groups.txt", header=None
)[0].astype(str).to_numpy()

# Select the two FCIBC02 populations.
parental_idx = np.flatnonzero(groups == "FCIBC02")
resistant_idx = np.flatnonzero(groups == "FCIBC02PR")

# Mean raw counts per cell, calculated without densifying the full matrix.
parental_mean = np.asarray(
    matrix[:, parental_idx].mean(axis=1)
).ravel()
resistant_mean = np.asarray(
    matrix[:, resistant_idx].mean(axis=1)
).ravel()

results = pd.DataFrame({
    "gene": genes,
    "parental_mean_raw_count": parental_mean,
    "resistant_mean_raw_count": resistant_mean,
})

results["mean_difference"] = (
    results["resistant_mean_raw_count"]
    - results["parental_mean_raw_count"]
)

results = results.sort_values("mean_difference", ascending=False)
output = RESULTS / "fcibc02_exploratory_expression_comparison.csv"
results.to_csv(output, index=False)

print("Parental cells:", len(parental_idx))
print("Resistant cells:", len(resistant_idx))
print("\nTop 15 genes with higher mean raw counts in resistant cells:")
print(results.head(15).to_string(index=False))
print("\nSaved:", output)
