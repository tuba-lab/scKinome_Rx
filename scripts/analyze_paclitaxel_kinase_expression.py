
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse


# --------------------------------------------------
# PATHS AND SETTINGS
# --------------------------------------------------

H5AD_PATH = Path("data/paclitaxel.h5ad")

MAPPING_PATH = Path(
    "results/Paclitaxel_Gene_Mapping/paclitaxel_gene_mapping.csv"
)

OUTPUT_DIR = Path("results/Paclitaxel_Kinase_Expression")
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

TARGET_GENES = [
    "LYN", "CDK4", "CDK6", "MAP3K8", "PLK2",
    "DUSP1", "DUSP4", "SRC", "FYN", "YES1",
    "JUN", "FOS"
]


# --------------------------------------------------
# STEP 1: LOAD DATA AND MAPPING
# --------------------------------------------------

print("\nLoading Paclitaxel dataset...")

adata = sc.read_h5ad(H5AD_PATH)
mapping = pd.read_csv(MAPPING_PATH)

mapping["ensembl_id_original"] = (
    mapping["ensembl_id_original"].astype(str)
)

mapping["gene_symbol"] = mapping["gene_symbol"].fillna("")

# Map each original var_name to its gene symbol
symbol_lookup = dict(
    zip(
        mapping["ensembl_id_original"],
        mapping["gene_symbol"]
    )
)

gene_symbols = pd.Series(
    adata.var_names.astype(str)
).map(symbol_lookup)

print("Dataset shape:", adata.shape)
print("Mapped symbols:", gene_symbols.notna().sum())


# --------------------------------------------------
# STEP 2: CHECK EXPRESSION MATRIX
# --------------------------------------------------

print("\nInspecting expression matrix...")

X = adata.X

if sparse.issparse(X):
    matrix_min = X.data.min() if X.nnz else 0
    matrix_max = X.data.max() if X.nnz else 0
    matrix_mean = X.data.mean() if X.nnz else 0
else:
    matrix_min = np.nanmin(X)
    matrix_max = np.nanmax(X)
    matrix_mean = np.nanmean(X)

print("Matrix type:", type(X))
print("Minimum stored value:", matrix_min)
print("Maximum stored value:", matrix_max)
print("Mean stored nonzero value:", matrix_mean)
print("Layers:", list(adata.layers.keys()))

# These values describe the stored matrix.
# We will not normalize or log-transform it here.


# --------------------------------------------------
# STEP 3: LOCATE TARGET GENES
# --------------------------------------------------

print("\nChecking target genes...")

gene_positions = {}

for gene in TARGET_GENES:

    positions = np.where(
        gene_symbols.fillna("").values == gene
    )[0]

    if len(positions) == 1:
        gene_positions[gene] = int(positions[0])
        print(gene, "FOUND")
    elif len(positions) > 1:
        print(gene, "DUPLICATE SYMBOLS - SKIPPED")
    else:
        print(gene, "NOT FOUND")


if not gene_positions:
    raise ValueError("No target genes were found.")


# --------------------------------------------------
# STEP 4: SUMMARIZE EXPRESSION BY CELL TYPE
# AND RESPONSE LABEL
# --------------------------------------------------

print("\nCalculating expression summaries...")

summary_rows = []

for gene, position in gene_positions.items():

    if sparse.issparse(X):
        expression = X[:, position].toarray().ravel()
    else:
        expression = np.asarray(X[:, position]).ravel()

    for (cell_type, response), indices in (
        adata.obs.groupby(
            ["cell_type", "response"],
            observed=True
        ).indices.items()
    ):

        values = expression[indices]

        summary_rows.append({
            "gene": gene,
            "cell_type": str(cell_type),
            "response_label": str(response),
            "n_cells": len(values),
            "mean_expression": float(np.mean(values)),
            "median_expression": float(np.median(values)),
            "detection_rate_percent": float(
                np.mean(values > 0) * 100
            ),
            "mean_expression_positive_cells": (
                float(np.mean(values[values > 0]))
                if np.any(values > 0)
                else 0.0
            )
        })


summary_df = pd.DataFrame(summary_rows)

summary_path = OUTPUT_DIR / "kinase_expression_by_group.csv"
summary_df.to_csv(summary_path, index=False)


# --------------------------------------------------
# STEP 5: CREATE A WIDE SUMMARY TABLE
# --------------------------------------------------

wide_df = summary_df.pivot_table(
    index="gene",
    columns=["cell_type", "response_label"],
    values="mean_expression"
)

wide_path = OUTPUT_DIR / "kinase_mean_expression_wide.csv"
wide_df.to_csv(wide_path)


# --------------------------------------------------
# STEP 6: CALCULATE DESCRIPTIVE WITHIN-CELL-LINE
# DIFFERENCES BETWEEN RESPONSE LABELS
# --------------------------------------------------

difference_rows = []

for gene in gene_positions:

    gene_data = summary_df[
        summary_df["gene"] == gene
    ]

    for cell_type in sorted(
        gene_data["cell_type"].unique()
    ):

        group_data = gene_data[
            gene_data["cell_type"] == cell_type
        ].set_index("response_label")

        if "0" not in group_data.index or "1" not in group_data.index:
            continue

        mean_0 = group_data.loc["0", "mean_expression"]
        mean_1 = group_data.loc["1", "mean_expression"]

        detection_0 = group_data.loc[
            "0", "detection_rate_percent"
        ]

        detection_1 = group_data.loc[
            "1", "detection_rate_percent"
        ]

        difference_rows.append({
            "gene": gene,
            "cell_type": cell_type,
            "mean_response_0": mean_0,
            "mean_response_1": mean_1,
            "mean_difference_1_minus_0": mean_1 - mean_0,
            "detection_response_0_percent": detection_0,
            "detection_response_1_percent": detection_1,
            "detection_difference_1_minus_0": (
                detection_1 - detection_0
            )
        })


difference_df = pd.DataFrame(difference_rows)

difference_path = (
    OUTPUT_DIR / "within_cell_line_response_differences.csv"
)

difference_df.to_csv(difference_path, index=False)


# --------------------------------------------------
# STEP 7: PRINT RESULTS
# --------------------------------------------------

print("\n" + "=" * 65)
print("PACLitAXEL KINASE EXPRESSION ANALYSIS")
print("=" * 65)

print("\nGROUP SIZES:")
print(
    adata.obs.groupby(
        ["cell_type", "response"],
        observed=True
    ).size().to_string()
)

print("\nMEAN EXPRESSION BY GROUP:")
print(
    summary_df[
        [
            "gene", "cell_type", "response_label",
            "n_cells", "mean_expression",
            "detection_rate_percent"
        ]
    ].round(4).to_string(index=False)
)

print("\nWITHIN-CELL-LINE DIFFERENCES (LABEL 1 - LABEL 0):")
print(difference_df.round(4).to_string(index=False))

print("\nFILES SAVED:")
print(summary_path)
print(wide_path)
print(difference_path)

print("\nAnalysis completed.")
print(
    "Note: response labels 0 and 1 are retained as numeric "
    "categories; their biological meaning must be verified."
)
print(
    "These are descriptive cell-level summaries, not "
    "independent biological-replicate statistical tests."
)
