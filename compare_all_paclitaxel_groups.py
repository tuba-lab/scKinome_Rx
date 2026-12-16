
import scanpy as sc
import pandas as pd
import numpy as np
from pathlib import Path

adata = sc.read_h5ad("data/GSE163836_normalized.h5ad")

candidates = [
    "CDK4", "CDK6", "ABL2", "AKT2", "AKT3",
    "PIK3CA", "PIK3R3", "MTOR", "MAPK6",
    "MAPK7", "MAPK13", "MAPK15", "CDK9",
    "CDK12", "CDK16", "CDK18", "CDK19"
]

groups = ["FCIBC02", "FCIBC02PR", "SUM149PR"]
gene_index = {
    str(g).upper(): i for i, g in enumerate(adata.var_names)
}

rows = []

for gene in candidates:
    if gene not in gene_index:
        print("Gene not found:", gene)
        continue

    x = adata.X[:, gene_index[gene]]
    if hasattr(x, "toarray"):
        x = x.toarray()
    x = np.asarray(x).ravel()

    for group in groups:
        mask = adata.obs["group"].astype(str).values == group
        values = x[mask]

        rows.append({
            "gene": gene,
            "group": group,
            "n_cells": len(values),
            "mean_expression": float(values.mean()),
            "median_expression": float(np.median(values)),
            "detection_fraction": float((values > 0).mean())
        })

result = pd.DataFrame(rows)
Path("results").mkdir(exist_ok=True)
result.to_csv(
    "results/paclitaxel_all_groups_summary.csv",
    index=False
)

print(result.round(5).to_string(index=False))
print("\nSaved: results/paclitaxel_all_groups_summary.csv")
