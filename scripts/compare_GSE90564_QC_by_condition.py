
import pandas as pd
from pathlib import Path

results_dir = Path("results")

metadata_file = results_dir / "GSE90564_sample_metadata_clean.csv"
qc_file = results_dir / "GSE90564_background_variability_all_samples.csv"

# Load both files
metadata = pd.read_csv(metadata_file)
qc = pd.read_csv(qc_file)

# Clean GEO sample IDs
metadata["GEO_ID"] = (
    metadata["GEO_ID"].astype(str).str.replace('"', '', regex=False).str.strip()
)

qc["Sample"] = qc["Sample"].astype(str).str.strip()

# Merge metadata with QC results
merged = metadata.merge(
    qc,
    left_on="GEO_ID",
    right_on="Sample",
    how="outer",
    indicator=True
)

print("\n1. MERGE VERIFICATION")
print(merged["_merge"].value_counts())

# Check for missing matches
unmatched = merged[merged["_merge"] != "both"]

if len(unmatched) > 0:
    print("\nWARNING: Unmatched samples:")
    print(unmatched[["GEO_ID", "Sample", "_merge"]].to_string(index=False))

else:
    print("All metadata and QC samples matched successfully.")

# Save merged sample-level report
merged.to_csv(
    results_dir / "GSE90564_combined_sample_QC.csv",
    index=False
)

# Keep successfully matched samples
matched = merged[merged["_merge"] == "both"].copy()

# Sample counts by cell line and condition
print("\n2. SAMPLE COUNTS")
print(
    matched.groupby(["Cell_Line", "Group"])
    .size()
    .unstack(fill_value=0)
)

# Compare QC metrics by cell line and condition
summary = (
    matched.groupby(["Cell_Line", "Group"])
    .agg(
        Sample_count=("GEO_ID", "count"),
        Mean_flagged_percent=("Flagged_percent", "mean"),
        Median_flagged_percent=("Flagged_percent", "median"),
        Mean_flagged_count=("Flagged_count", "mean"),
        Total_flagged_features=("Flagged_count", "sum"),
        Mean_unflagged_background_variability=(
            "Unflagged_median_gBGPixSDev", "mean"
        )
    )
    .reset_index()
)

summary.to_csv(
    results_dir / "GSE90564_QC_condition_comparison.csv",
    index=False
)

print("\n3. PARENTAL VS RESISTANT QC COMPARISON")
print(summary.round(4).to_string(index=False))

# Calculate parental minus resistant differences
wide = summary.pivot(
    index="Cell_Line",
    columns="Group",
    values="Mean_flagged_percent"
)

if {"Parental", "Resistant"}.issubset(wide.columns):
    wide["Parental_minus_Resistant"] = (
        wide["Parental"] - wide["Resistant"]
    )

    wide.to_csv(
        results_dir / "GSE90564_QC_parental_resistant_difference.csv"
    )

    print("\n4. PARENTAL MINUS RESISTANT DIFFERENCE")
    print(wide.round(4).to_string())

print("\nAll reports saved successfully.")
