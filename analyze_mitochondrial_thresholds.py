
import scanpy as sc
import pandas as pd

# Load dataset
adata = sc.read_h5ad("data/GSE163836_normalized.h5ad")

# Select parental and resistant cells
adata = adata[
    adata.obs["group"].isin(["FCIBC02", "FCIBC02PR"])
].copy()

thresholds = [5, 8, 10, 12, 15, 20]

results = []

for group in ["FCIBC02", "FCIBC02PR"]:

    values = adata.obs.loc[
        adata.obs["group"] == group,
        "pct_counts_mt"
    ]

    for threshold in thresholds:

        count = (values > threshold).sum()
        percentage = (count / len(values)) * 100

        results.append({
            "group": group,
            "mitochondrial_threshold": threshold,
            "cells_above_threshold": count,
            "total_cells": len(values),
            "percentage_above_threshold": round(percentage, 2)
        })

results_df = pd.DataFrame(results)

print(results_df.to_string(index=False))

results_df.to_csv(
    "results/qc_comparison/mitochondrial_threshold_analysis.csv",
    index=False
)

print("\nResults saved successfully.")
