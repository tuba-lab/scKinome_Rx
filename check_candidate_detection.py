
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse

ROOT = Path(__file__).resolve().parent
adata = sc.read_h5ad(ROOT / "data" / "GSE163836_prepared.h5ad")

genes_to_check = ["CDK4", "CDK6", "ABL2", "AKT3"]
groups_to_check = ["FCIBC02", "FCIBC02PR"]

rows = []

for group in groups_to_check:
    subset = adata[adata.obs["group"] == group]

    for gene in genes_to_check:
        if gene not in subset.var_names:
            continue

        x = subset[:, gene].layers["original_counts"]
        values = x.toarray().ravel() if sparse.issparse(x) else np.asarray(x).ravel()

        rows.append({
            "group": group,
            "gene": gene,
            "cells": len(values),
            "cells_expressing": int((values > 0).sum()),
            "percent_expressing": round(100 * (values > 0).mean(), 2),
            "mean_raw_count": round(float(values.mean()), 3),
        })

result = pd.DataFrame(rows)
print(result.to_string(index=False))

result.to_csv(
    ROOT / "results" / "candidate_detection_summary.csv",
    index=False,
)
print("\nSaved results/candidate_detection_summary.csv")
