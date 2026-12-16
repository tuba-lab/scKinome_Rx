                                                                                                                                                                                                                            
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

# Verify the required metadata
print("Group counts:")
print(adata.obs["group"].value_counts())

# Compare FCIBC02 parental vs FCIBC02PR
groups = {
    "parental": "FCIBC02",
    "resistant": "FCIBC02PR"
}

gene_to_index = {
    str(gene).upper(): i
    for i, gene in enumerate(adata.var_names)
}

rows = []

for gene in candidates:
    if gene not in gene_to_index:
        print("Gene not found:", gene)
        continue

    values = adata.X[:, gene_to_index[gene]]
    if hasattr(values, "toarray"):
        values = values.toarray()
    values = np.asarray(values).ravel()

    for label, group_name in groups.items():
        mask = (
            adata.obs["group"].astype(str).values == group_name
        )
        x = values[mask]

        rows.append({
            "gene": gene,
            "group": label,
            "n_cells": len(x),
            "mean_expression": float(x.mean()),
            "median_expression": float(np.median(x)),
            "detected_cells": int((x > 0).sum()),
            "detection_fraction": float((x > 0).mean())
        })

summary = pd.DataFrame(rows)

means = summary.pivot(
    index="gene", columns="group", values="mean_expression"
)
detection = summary.pivot(
    index="gene", columns="group", values="detection_fraction"
)

comparison = pd.DataFrame({
    "gene": means.index,
    "parental_mean": means["parental"].values,
    "resistant_mean": means["resistant"].values,
    "mean_difference": (
        means["resistant"] - means["parental"]
    ).values,
    "parental_detection": detection["parental"].values,
    "resistant_detection": detection["resistant"].values,
    "detection_difference": (
        detection["resistant"] - detection["parental"]
    ).values
})

Path("results").mkdir(exist_ok=True)

summary.to_csv(
    "results/paclitaxel_candidate_group_summary.csv",
    index=False
)
comparison.to_csv(
    "results/paclitaxel_candidate_comparison.csv",
    index=False
)

print("\nCandidate gene comparison:")
print(comparison.round(5).to_string(index=False))

print("\nSaved results to the results folder.")
