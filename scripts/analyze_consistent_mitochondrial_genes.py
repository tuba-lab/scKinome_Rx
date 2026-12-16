
import pandas as pd
from pathlib import Path

# Project folders
BASE = Path(__file__).resolve().parent.parent
RESULTS = BASE / "results"
INPUT = RESULTS / "cross_dataset_mitochondrial_validation"
OUTPUT = INPUT / "consistent_19_gene_analysis"
OUTPUT.mkdir(parents=True, exist_ok=True)

# The 19 genes showing the same direction across all three datasets
genes = [
    "MRPL17", "MRPL18", "MRPL2", "MRPL27", "MRPL3",
    "MRPL36", "MRPL37", "MRPL40", "MRPL49", "MRPL51",
    "MRPL54", "MRPS10", "MRPS11", "MRPS18A", "MRPS21",
    "MRPS27", "MRPS34", "MRPS5", "MRPS9"
]

# Input files
long_file = INPUT / "mitochondrial_common_gene_results_long.csv"
cell_file = INPUT / "GSE90564_mitochondrial_cell_line_results.csv"

# Read data
long_df = pd.read_csv(long_file)
cell_df = pd.read_csv(cell_file)

print("\nDATASET-LEVEL COLUMNS:")
print(long_df.columns.tolist())

print("\nGSE90564 CELL-LINE COLUMNS:")
print(cell_df.columns.tolist())


def find_column(df, possible_names):
    """Find a column using a list of possible names."""
    lookup = {str(col).lower(): col for col in df.columns}

    for name in possible_names:
        if name.lower() in lookup:
            return lookup[name.lower()]

    return None


# Identify gene columns
long_gene_col = find_column(
    long_df, ["Gene", "Gene_Symbol", "gene_symbol", "gene"]
)

cell_gene_col = find_column(
    cell_df, ["Gene", "Gene_Symbol", "gene_symbol", "gene"]
)

if long_gene_col is None or cell_gene_col is None:
    raise ValueError("Could not identify gene columns. Check the printed column names.")

# Filter the 19 genes
long_selected = long_df[
    long_df[long_gene_col].astype(str).str.upper().isin(genes)
].copy()

cell_selected = cell_df[
    cell_df[cell_gene_col].astype(str).str.upper().isin(genes)
].copy()

# Save detailed dataset-level results
long_selected.to_csv(
    OUTPUT / "19_genes_three_dataset_results.csv",
    index=False
)

# Save individual GSE90564 cell-line results
cell_selected.to_csv(
    OUTPUT / "19_genes_GSE90564_cell_line_results.csv",
    index=False
)

# Calculate descriptive consistency across the five cell lines
effect_col = find_column(
    cell_selected, ["Effect", "Log2_Fold_Change", "log2FoldChange", "logFC"]
)

line_col = find_column(
    cell_selected, ["Cell_Line", "CellLine", "cell_line"]
)

if effect_col is None or line_col is None:
    raise ValueError(
        "Could not identify effect or cell-line columns. "
        "Check the printed column names."
    )

cell_selected[effect_col] = pd.to_numeric(
    cell_selected[effect_col], errors="coerce"
)

summary = (
    cell_selected.dropna(subset=[effect_col])
    .groupby(cell_gene_col)
    .agg(
        Number_of_Cell_Lines=(line_col, "nunique"),
        Positive_Cell_Lines=(
            effect_col, lambda x: (x > 0).sum()
        ),
        Negative_Cell_Lines=(
            effect_col, lambda x: (x < 0).sum()
        ),
        Median_Log2_Fold_Change=(effect_col, "median"),
        Mean_Log2_Fold_Change=(effect_col, "mean")
    )
    .reset_index()
)

summary["Majority_Direction"] = summary.apply(
    lambda row:
        "Up" if row["Positive_Cell_Lines"] > row["Negative_Cell_Lines"]
        else "Down" if row["Negative_Cell_Lines"] > row["Positive_Cell_Lines"]
        else "Mixed",
    axis=1
)

summary.to_csv(
    OUTPUT / "19_genes_GSE90564_consistency_summary.csv",
    index=False
)

print("\n" + "=" * 60)
print("19-GENE MITOCHONDRIAL ANALYSIS COMPLETED")
print("=" * 60)

print(f"\nGenes selected: {len(genes)}")
print(f"Dataset-level rows found: {len(long_selected)}")
print(f"GSE90564 cell-line rows found: {len(cell_selected)}")

print("\nGSE90564 consistency summary:")
print(summary.to_string(index=False))

print(f"\nOutput folder:\n{OUTPUT}")
