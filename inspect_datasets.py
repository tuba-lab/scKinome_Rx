
from pathlib import Path
import json
import warnings

import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse

# =====================================================
# 1. PROJECT PATHS
# =====================================================

BASE_DIR = Path(__file__).resolve().parent
DATA_DIR = BASE_DIR / "data"
RESULTS_DIR = BASE_DIR / "results"

RESULTS_DIR.mkdir(parents=True, exist_ok=True)

DATASETS = {
    "Paclitaxel": DATA_DIR / "paclitaxel.h5ad",
    "Palbociclib": DATA_DIR / "palbociclib.h5ad",
}

# Metadata columns that may contain response labels
LABEL_CANDIDATES = [
    "response",
    "drug_response",
    "sensitivity",
    "sensitive_resistant",
    "resistance",
    "condition",
    "treatment",
    "drug",
]

# =====================================================
# 2. HELPER FUNCTION FOR EXPRESSION STATISTICS
# =====================================================

def expression_statistics(matrix):
    """Calculate basic statistics without densifying a sparse matrix."""

    if sparse.issparse(matrix):
        values = matrix.data
        total_values = matrix.shape[0] * matrix.shape[1]
        zero_count = total_values - matrix.nnz
    else:
        values = np.asarray(matrix).ravel()
        total_values = values.size
        zero_count = int(np.count_nonzero(values == 0))

    if values.size == 0:
        return {"status": "Empty expression matrix"}

    finite = np.isfinite(values)

    if not finite.all():
        valid_values = values[finite]
    else:
        valid_values = values

    if valid_values.size == 0:
        return {"status": "No finite expression values"}

    return {
        "minimum": float(valid_values.min()),
        "maximum": float(valid_values.max()),
        "mean_of_stored_values": float(valid_values.mean()),
        "zero_fraction": float(zero_count / total_values),
        "non_finite_stored_values": int((~finite).sum()),
        "negative_stored_values": int((valid_values < 0).sum()),
        "matrix_type": type(matrix).__name__,
        "shape": list(matrix.shape),
    }


# =====================================================
# 3. INSPECT ONE DATASET
# =====================================================

def inspect_dataset(dataset_name, file_path):

    print("\n" + "=" * 65)
    print(f"DATASET: {dataset_name}")
    print("=" * 65)

    if not file_path.exists():
        print(f"ERROR: File not found: {file_path}")
        print("Check the filename and the data folder.")
        return None

    print(f"File: {file_path}")
    print("Loading H5AD file...")

    adata = sc.read_h5ad(file_path)

    # Basic dimensions
    print("\n--- BASIC INFORMATION ---")
    print("Cells:", adata.n_obs)
    print("Genes:", adata.n_vars)
    print("Matrix shape:", adata.shape)
    print("Expression matrix type:", type(adata.X).__name__)

    print("\n--- AVAILABLE DATA ---")
    print("Observation columns:", list(adata.obs.columns))
    print("Gene metadata columns:", list(adata.var.columns))
    print("Layers:", list(adata.layers.keys()))
    print("Unstructured metadata keys:", list(adata.uns.keys()))
    print("Raw matrix available:", adata.raw is not None)

    # Save cell metadata
    metadata_path = RESULTS_DIR / f"{dataset_name.lower()}_metadata.csv"
    adata.obs.to_csv(metadata_path)

    # Save gene metadata
    genes_path = RESULTS_DIR / f"{dataset_name.lower()}_genes.csv"
    adata.var.to_csv(genes_path)

    print("\nCell metadata saved:", metadata_path.name)
    print("Gene metadata saved:", genes_path.name)

    # Inspect metadata columns
    print("\n--- FIRST FIVE CELLS ---")
    print(adata.obs.head().to_string())

    # Missing values in metadata
    print("\n--- MISSING METADATA ---")
    missing = adata.obs.isna().sum()
    print(missing[missing > 0].to_string() if missing.any()
          else "No missing metadata values.")

    # Possible response labels
    print("\n--- POSSIBLE RESPONSE/TREATMENT COLUMNS ---")

    found_labels = []

    for column in adata.obs.columns:
        if column.lower() in LABEL_CANDIDATES:
            found_labels.append(column)

    if found_labels:
        for column in found_labels:
            print(f"\nColumn: {column}")
            print(adata.obs[column].value_counts(
                dropna=False
            ).to_string())
    else:
        print("No exact candidate column found.")
        print("Review all observation columns printed above.")

    # Check useful experimental metadata
    print("\n--- CELL LINE / BATCH / SAMPLE COLUMNS ---")

    for column in adata.obs.columns:
        name = column.lower()

        if any(word in name for word in [
            "cell_type", "cell_line", "sample",
            "patient", "batch", "replicate",
            "treatment", "drug", "response"
        ]):
            print(f"\n{column}:")
            print(
                adata.obs[column]
                .value_counts(dropna=False)
                .head(30)
                .to_string()
            )

    # Expression statistics
    print("\n--- EXPRESSION MATRIX STATISTICS ---")

    stats = expression_statistics(adata.X)

    for key, value in stats.items():
        print(f"{key}: {value}")

    # Duplicate gene identifiers
    print("\n--- GENE IDENTIFIERS ---")
    print("First 20 genes:", adata.var_names[:20].tolist())
    print("Unique gene identifiers:", adata.var_names.is_unique)
    print("Duplicate gene identifiers:",
          int(adata.var_names.duplicated().sum()))

    # Save a small report for this dataset
    report = {
        "dataset": dataset_name,
        "file": file_path.name,
        "cells": int(adata.n_obs),
        "genes": int(adata.n_vars),
        "observation_columns": list(adata.obs.columns),
        "gene_metadata_columns": list(adata.var.columns),
        "layers": list(adata.layers.keys()),
        "raw_available": adata.raw is not None,
        "candidate_label_columns": found_labels,
        "expression_statistics": stats,
        "unique_gene_identifiers": bool(adata.var_names.is_unique),
    }

    report_path = RESULTS_DIR / f"{dataset_name.lower()}_report.json"

    with open(report_path, "w", encoding="utf-8") as file:
        json.dump(report, file, indent=4, allow_nan=False)

    print("\nReport saved:", report_path.name)

    return adata


# =====================================================
# 4. INSPECT BOTH DATASETS
# =====================================================

def main():

    print("scKinome-Rx: Dataset Inspection")
    print("This program does not train a model or modify datasets.")

    loaded = {}

    for name, path in DATASETS.items():
        try:
            adata = inspect_dataset(name, path)
            if adata is not None:
                loaded[name] = adata
        except Exception as error:
            print(f"\nERROR while reading {name}: {error}")
            print("Check the file and its metadata.")

    # Compare gene identifiers
    if len(loaded) == 2:
        pac = loaded["Paclitaxel"]
        pal = loaded["Palbociclib"]

        pac_genes = set(pac.var_names)
        pal_genes = set(pal.var_names)
        common_genes = pac_genes & pal_genes

        print("\n" + "=" * 65)
        print("CROSS-DATASET COMPARISON")
        print("=" * 65)
        print("Paclitaxel genes:", len(pac_genes))
        print("Palbociclib genes:", len(pal_genes))
        print("Common gene identifiers:", len(common_genes))

        print(
            "\nNote: matching gene identifiers do not guarantee "
            "matching expression scales or compatible response labels."
        )

        comparison = {
            "paclitaxel_gene_count": len(pac_genes),
            "palbociclib_gene_count": len(pal_genes),
            "common_gene_count": len(common_genes),
            "same_gene_identifiers": pac.var_names.equals(
                pal.var_names
            ),
        }

        comparison_path = RESULTS_DIR / "dataset_comparison.json"

        with open(comparison_path, "w", encoding="utf-8") as file:
            json.dump(comparison, file, indent=4)

        print("Comparison saved:", comparison_path.name)

    print("\nInspection finished.")
    print("Check the results folder for reports and metadata.")


if __name__ == "__main__":
    main()
