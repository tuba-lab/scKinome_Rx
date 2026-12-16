
from pathlib import Path

import scanpy as sc
import numpy as np
import pandas as pd
from scipy import sparse

ROOT = Path(__file__).resolve().parent

files = {
    "GSE163836_prepared": ROOT / "data" / "GSE163836_prepared.h5ad",
    "GSE163836_normalized": ROOT / "data" / "GSE163836_normalized.h5ad",
    "Paclitaxel_integrated": ROOT / "data" / "paclitaxel.h5ad",
}

results = []

for name, path in files.items():

    print(f"\n========== {name} ==========")

    adata = sc.read_h5ad(path)

    X = adata.X

    if sparse.issparse(X):
        totals = np.asarray(X.sum(axis=1)).ravel()
        values = X.data
    else:
        totals = np.asarray(X.sum(axis=1)).ravel()
        values = np.asarray(X).ravel()

    summary = {
        "dataset": name,
        "cells": adata.n_obs,
        "genes": adata.n_vars,
        "minimum_cell_total": totals.min(),
        "median_cell_total": np.median(totals),
        "mean_cell_total": totals.mean(),
        "maximum_cell_total": totals.max(),
        "minimum_expression": values.min() if values.size else np.nan,
        "median_expression": np.median(values) if values.size else np.nan,
        "maximum_expression": values.max() if values.size else np.nan,
    }

    results.append(summary)

    for key, value in summary.items():
        print(f"{key}: {value}")

output = ROOT / "results" / "expression_scale_comparison.csv"

pd.DataFrame(results).to_csv(output, index=False)

print("\nSaved comparison:", output)
print("\n========== COMPARISON COMPLETED ==========")
