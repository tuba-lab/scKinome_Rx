
import pandas as pd
from pathlib import Path

# Input files
signature_file = Path(
    "results/GSE90564_mito_signature_sample_expression.csv"
)
metadata_file = Path(
    "results/GSE90564_sample_metadata_clean.csv"
)

# Read files
signature = pd.read_csv(signature_file)
metadata = pd.read_csv(metadata_file)

# Clean quotation marks from GEO sample IDs
metadata["GEO_ID"] = (
    metadata["GEO_ID"].astype(str).str.replace('"', '', regex=False)
)

# Merge expression and metadata
merged = signature.merge(
    metadata,
    left_on="Sample",
    right_on="GEO_ID",
    how="inner"
)

# Check matching
print("Matched samples:", len(merged))

# Calculate mean signature expression by cell line and group
summary = (
    merged.groupby(["Cell_Line", "Group"])
    ["Mean_signature_expression"]
    .agg(["mean", "std", "count"])
    .reset_index()
)

print("\nGroup summary:")
print(summary.to_string(index=False))

# Calculate resistant minus parental differences
wide = summary.pivot(
    index="Cell_Line",
    columns="Group",
    values="mean"
)

wide["Resistant_minus_Parental"] = (
    wide["Resistant"] - wide["Parental"]
)

print("\nCell-line comparisons:")
print(wide.to_string())

# Save outputs
summary.to_csv(
    "results/GSE90564_mito_signature_group_summary.csv",
    index=False
)

wide.to_csv(
    "results/GSE90564_mito_signature_group_differences.csv"
)

print("\nComparison completed and files saved.")
