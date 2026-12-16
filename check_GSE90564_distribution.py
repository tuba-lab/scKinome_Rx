
import gzip
import os
from io import StringIO

import pandas as pd
import numpy as np
import matplotlib

# Non-interactive backend: figures are saved without popup windows
matplotlib.use("Agg")

import matplotlib.pyplot as plt


# ============================================================
# GSE90564: EXPRESSION DISTRIBUTION AND QC ANALYSIS
# ============================================================

BASE_DIR = os.path.dirname(os.path.abspath(__file__))

DATA_DIR = os.path.join(BASE_DIR, "data")
RESULTS_DIR = os.path.join(BASE_DIR, "results")

os.makedirs(RESULTS_DIR, exist_ok=True)

INPUT_FILE = os.path.join(
    DATA_DIR,
    "GSE90564_series_matrix.txt.gz"
)


# ============================================================
# HELPER FUNCTION: SAVE FIGURE SAFELY
# ============================================================

def save_figure(fig, filename):

    output_path = os.path.join(RESULTS_DIR, filename)

    try:
        fig.savefig(
            output_path,
            dpi=300,
            format="png",
            bbox_inches="tight"
        )

        print(f"Saved: {filename}")

    except Exception as error:

        print(f"ERROR saving {filename}: {error}")
        raise

    finally:
        plt.close(fig)


# ============================================================
# 1. LOAD GEO SERIES MATRIX
# ============================================================

print("=" * 60)
print("GSE90564 EXPRESSION DISTRIBUTION ANALYSIS")
print("=" * 60)

print("\nLoading expression matrix...")

if not os.path.exists(INPUT_FILE):
    raise FileNotFoundError(
        f"Input file not found:\n{INPUT_FILE}"
    )

with gzip.open(
    INPUT_FILE,
    "rt",
    encoding="utf-8",
    errors="replace"
) as file:

    lines = file.readlines()


# Find expression table boundaries
start_index = None
end_index = None

for i, line in enumerate(lines):

    if "!series_matrix_table_begin" in line:
        start_index = i + 1

    elif "!series_matrix_table_end" in line:
        end_index = i
        break


if start_index is None or end_index is None:

    raise ValueError(
        "Could not locate the expression table in the GEO file."
    )


expression_lines = lines[start_index:end_index]

print("Reading expression table...")

expression_data = pd.read_csv(
    StringIO("".join(expression_lines)),
    sep="\t"
)


# ============================================================
# 2. CLEAN EXPRESSION DATA
# ============================================================

print("\nCleaning expression data...")

# First column contains probe IDs
probe_ids = expression_data.iloc[:, 0].copy()

# Remaining columns contain expression values
expression = expression_data.iloc[:, 1:].copy()

# Convert values to numeric
expression = expression.apply(
    pd.to_numeric,
    errors="coerce"
)

# Identify rows containing invalid values
valid_rows = expression.notna().all(axis=1)

# Remove invalid rows
expression = expression.loc[valid_rows].copy()

probe_ids = probe_ids.loc[valid_rows].copy()

# Reset indices
expression.reset_index(drop=True, inplace=True)
probe_ids.reset_index(drop=True, inplace=True)


# ============================================================
# 3. BASIC DATASET QC
# ============================================================

print("\nPerforming basic QC...")

print(f"Number of probes: {expression.shape[0]}")
print(f"Number of samples: {expression.shape[1]}")

missing_values = expression.isna().sum().sum()

non_numeric_values = expression.isna().sum().sum()

print(f"Missing values: {missing_values}")
print(f"Non-numeric values: {non_numeric_values}")


# Check negative values
negative_values = (expression < 0).sum().sum()

# Check zero values
zero_values = (expression == 0).sum().sum()

print(f"Negative values: {negative_values}")
print(f"Zero values: {zero_values}")


# ============================================================
# 4. EXPRESSION SUMMARY STATISTICS
# ============================================================

print("\nExpression summary:")

summary = expression.describe().T

summary = summary[
    ["min", "max", "mean", "std", "50%"]
]

print(summary)

summary.to_csv(
    os.path.join(
        RESULTS_DIR,
        "GSE90564_expression_summary.csv"
    )
)


# ============================================================
# 5. RAW EXPRESSION DISTRIBUTION
# ============================================================

print("\nGenerating raw expression distribution...")

fig, ax = plt.subplots(figsize=(10, 6))

ax.hist(
    expression.values.flatten(),
    bins=100
)

ax.set_xlabel("Expression Value")
ax.set_ylabel("Frequency")
ax.set_title("GSE90564 Raw Expression Distribution")

fig.tight_layout()

save_figure(
    fig,
    "GSE90564_raw_expression_distribution.png"
)


# ============================================================
# 6. EXPLORATORY LOG2 TRANSFORMATION
# ============================================================

print("\nGenerating log2-transformed distribution...")

# Exploratory transformation ONLY
# This is not the final normalization method

log_expression = np.log2(
    expression.clip(lower=0) + 1
)

fig, ax = plt.subplots(figsize=(10, 6))

ax.hist(
    log_expression.values.flatten(),
    bins=100
)

ax.set_xlabel("log2(Expression + 1)")
ax.set_ylabel("Frequency")
ax.set_title(
    "GSE90564 Exploratory Log2 Expression Distribution"
)

fig.tight_layout()

save_figure(
    fig,
    "GSE90564_log2_expression_distribution.png"
)


# ============================================================
# 7. RAW SAMPLE-WISE EXPRESSION DISTRIBUTION
# ============================================================

print("\nGenerating raw sample distribution plot...")

fig, ax = plt.subplots(figsize=(16, 8))

ax.boxplot(
    expression.values,
    showfliers=False
)

ax.set_xlabel("Samples")
ax.set_ylabel("Expression Value")
ax.set_title(
    "GSE90564 Raw Expression Distribution Across Samples"
)

ax.set_xticks(
    np.arange(1, expression.shape[1] + 1)
)

ax.set_xticklabels(
    expression.columns,
    rotation=90
)

fig.tight_layout()

save_figure(
    fig,
    "GSE90564_sample_distribution.png"
)


# ============================================================
# 8. LOG2 SAMPLE-WISE EXPRESSION DISTRIBUTION
# ============================================================

print("\nGenerating log2 sample distribution plot...")

fig, ax = plt.subplots(figsize=(16, 8))

ax.boxplot(
    log_expression.values,
    showfliers=False
)

ax.set_xlabel("Samples")
ax.set_ylabel("log2(Expression + 1)")
ax.set_title(
    "GSE90564 Log2 Expression Distribution Across Samples"
)

ax.set_xticks(
    np.arange(1, log_expression.shape[1] + 1)
)

ax.set_xticklabels(
    log_expression.columns,
    rotation=90
)

fig.tight_layout()

save_figure(
    fig,
    "GSE90564_log2_sample_distribution.png"
)


# ============================================================
# 9. SAMPLE-WISE DISTRIBUTION SUMMARY
# ============================================================

print("\nSaving distribution summary...")

distribution_summary = pd.DataFrame({

    "Sample": expression.columns,

    "Minimum": expression.min().values,

    "Maximum": expression.max().values,

    "Mean": expression.mean().values,

    "Median": expression.median().values,

    "Standard_Deviation": expression.std().values,

    "Missing_Values": expression.isna().sum().values,

    "Zero_Values": (expression == 0).sum().values,

    "Negative_Values": (expression < 0).sum().values

})


distribution_summary.to_csv(
    os.path.join(
        RESULTS_DIR,
        "GSE90564_distribution_summary.csv"
    ),
    index=False
)


# ============================================================
# 10. FINAL QC REPORT
# ============================================================

print("\n" + "=" * 60)
print("ANALYSIS COMPLETED SUCCESSFULLY")
print("=" * 60)

print(f"\nProbes analyzed: {expression.shape[0]}")
print(f"Samples analyzed: {expression.shape[1]}")

print(f"Missing values: {missing_values}")
print(f"Non-numeric values: {non_numeric_values}")
print(f"Negative values: {negative_values}")
print(f"Zero values: {zero_values}")

print("\nResults saved in:")

print(RESULTS_DIR)

print("\nGenerated files:")

print("1. GSE90564_expression_summary.csv")

print("2. GSE90564_raw_expression_distribution.png")

print("3. GSE90564_log2_expression_distribution.png")

print("4. GSE90564_sample_distribution.png")

print("5. GSE90564_log2_sample_distribution.png")

print("6. GSE90564_distribution_summary.csv")

print("\nNo differential expression analysis was performed.")

print("No final normalization was performed.")

print("Log2 transformation was used only for exploratory visualization.")

print("\nAll figures were saved and closed automatically.")

print("=" * 60)
