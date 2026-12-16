
import scanpy as sc
import pandas as pd
import numpy as np

adata = sc.read_h5ad("data/palbociclib.h5ad")
mapping = pd.read_csv("results/palbociclib_ensembl_to_symbol.csv")

symbol_map = (
    mapping.dropna(subset=["gene_symbol"])
    .drop_duplicates("ensembl_id")
    .set_index("ensembl_id")["gene_symbol"]
)

gene_symbols = [
    symbol_map.get(str(g).split(".")[0], None)
    for g in adata.var_names
]

candidates = [
    "CDK4", "CDK6", "ABL2", "AKT2", "AKT3",
    "PIK3CA", "PIK3R3", "MTOR", "MAPK6",
    "MAPK7", "MAPK13", "MAPK15", "CDK9",
    "CDK12", "CDK16", "CDK18", "CDK19"
]

rows = []

for gene in candidates:
    indices = [
        i for i, symbol in enumerate(gene_symbols)
        if symbol == gene
    ]

    if not indices:
        continue

    # Avoid silently combining duplicate gene-symbol entries.
    if len(indices) > 1:
        print(f"Warning: {gene} has {len(indices)} matching columns")

    gene_values = adata.X[:, indices[0]]
    if hasattr(gene_values, "toarray"):
        gene_values = gene_values.toarray()
    gene_values = np.asarray(gene_values).ravel()

    for group in ["control", "Pal", "palbociclib"]:
        mask = adata.obs["drug"].astype(str).values == group
        values = gene_values[mask]

        rows.append({
            "gene": gene,
            "group": group,
            "n_cells": int(mask.sum()),
            "mean_expression": float(values.mean()),
            "median_expression": float(np.median(values)),
            "detected_cells": int((values > 0).sum()),
            "detection_fraction": float((values > 0).mean())
        })

results = pd.DataFrame(rows)
results.to_csv(
    "results/palbociclib_candidate_expression.csv",
    index=False
)

print(results.round(5).to_string(index=False))
print("\nSaved: results/palbociclib_candidate_expression.csv")
