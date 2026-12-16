
import pandas as pd

# Read sample distribution summary
summary = pd.read_csv(
    "results/GSE90564_biological_sample_distribution.csv",
    index_col=0
)

# Read sample metadata
metadata = pd.read_csv(
    "results/GSE90564_sample_metadata_clean.csv"
)

metadata["GEO_ID"] = (
    metadata["GEO_ID"].astype(str)
    .str.strip().str.strip('"')
)

# Add GEO sample IDs to summary
summary = summary.reset_index()
summary = summary.rename(columns={"index": "GEO_ID"})

# Match sample information
combined = metadata.merge(
    summary,
    on="GEO_ID",
    how="inner",
    validate="one_to_one"
)

# Display useful columns
columns = [
    "GEO_ID",
    "Cell_Line",
    "Group",
    "Replicate_Corrected",
    "Median",
    "Q1",
    "Q3"
]

print("\nEXPRESSION MEDIANS BY BIOLOGICAL GROUP")
print("=" * 75)

print(
    combined[columns]
    .sort_values(["Cell_Line", "Group", "Replicate_Corrected"])
    .round(3)
    .to_string(index=False)
)

print("\nGROUP-LEVEL SUMMARY")
print("=" * 75)

group_summary = combined.groupby(
    ["Cell_Line", "Group"]
)["Median"].agg(["mean", "std", "min", "max"])

print(group_summary.round(3).to_string())

combined.to_csv(
    "results/GSE90564_expression_medians_with_metadata.csv",
    index=False
)

print("\nSaved expression median comparison.")
