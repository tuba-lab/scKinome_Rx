
from pathlib import Path
import pandas as pd
import scanpy as sc
import numpy as np

# Project paths
project = Path.cwd()
input_file = project / "data" / "GSE163836_normalized.h5ad"
results_dir = project / "results"

output_file = results_dir / "GSE163836_six_gene_three_group_comparison.csv"

if not input_file.exists():
    raise FileNotFoundError(f"Could not find: {input_file}")

# Genes to investigate
genes = ["FOS", "DUSP1", "DUSP4", "JUN", "CDK4", "CDK6"]

# Load the existing normalized dataset
adata = sc.read_h5ad(input_file)

print("Dataset shape:", adata.shape)
print("Available observation columns:", list(adata.obs.columns))

# Identify the cell-population labels
if "group" in adata.obs.columns:
    group_col = "group"
elif "cell_group" in adata.obs.columns:
    group_col = "cell_group"
else:
    raise KeyError(
        "Could not identify the group labels. "
        "Inspect adata.obs.columns before proceeding."
    )

# Identify gene symbols
if "gene_symbols" in adata.var.columns:
    gene_symbols = adata.var["gene_symbols"].astype(str)
elif "gene_symbol" in adata.var.columns:
    gene_symbols = adata.var["gene_symbol"].astype(str)
elif "symbol" in adata.var.columns:
    gene_symbols = adata.var["symbol"].astype(str)
else:
    gene_symbols = pd.Series(
        adata.var_names.astype(str),
        index=adata.var_names
    )

gene_symbols_upper = gene_symbols.str.upper()

# Use the first matching feature for each gene symbol.
# Report missing or duplicated symbols explicitly.
selected = {}

for gene in genes:
    matches = list(adata.var_names[gene_symbols_upper == gene])

    if len(matches) == 0:
        print(f"WARNING: {gene} was not found.")
    else:
        selected[gene] = matches[0]
        if len(matches) > 1:
            print(
                f"WARNING: {gene} has {len(matches)} matching features; "
                f"using {matches[0]} for this exploratory summary."
            )

if not selected:
    raise ValueError(
        "None of the requested gene symbols were found. "
        "Check adata.var_names and adata.var columns."
    )

# Extract per-cell expression values from the normalized matrix
expression = adata[:, list(selected.values())].to_df()

# Rename features to gene symbols
expression = expression.rename(
    columns={feature: gene for gene, feature in selected.items()}
)

expression["group"] = adata.obs[group_col].astype(str).to_numpy()

# Summarize each gene in each population
records = []

for group, subset in expression.groupby("group", observed=True):
    for gene in selected:
        values = subset[gene].dropna()

        if len(values) == 0:
            continue

        records.append({
            "group": group,
            "gene": gene,
            "n_cells": len(values),
            "mean_expression": values.mean(),
            "median_expression": values.median(),
            "detected_cells": int((values > 0).sum()),
            "detection_fraction": float((values > 0).mean()),
        })

summary = pd.DataFrame(records)

# Calculate descriptive differences relative to FCIBC02
means = summary.pivot(
    index="gene",
    columns="group",
    values="mean_expression"
)

for group in ["FCIBC02PR", "SUM149PR"]:
    if "FCIBC02" in means.columns and group in means.columns:
        means[f"{group}_minus_FCIBC02"] = (
            means[group] - means["FCIBC02"]
        )

difference_columns = [
    c for c in means.columns
    if c.endswith("_minus_FCIBC02")
]

differences = means[difference_columns].reset_index()

summary = summary.merge(differences, on="gene", how="left")

summary.to_csv(output_file, index=False)

print("\nGene features selected:")
for gene, feature in selected.items():
    print(f"{gene}: {feature}")

print("\nThree-group gene expression summary:")
print(summary.to_string(index=False))

print("\nSaved to:")
print(output_file)

print(
    "\nInterpretation note: these are descriptive cell-level summaries. "
    "They do not establish independent biological replication or "
    "statistical significance."
)
