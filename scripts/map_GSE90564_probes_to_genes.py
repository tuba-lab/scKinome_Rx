
import pandas as pd
from pathlib import Path

# Input files
expression_file = Path(
    "results/GSE90564_75th_percentile_log2.csv"
)
platform_file = Path("data/GPL13607_platform_full.txt")

# Read expression matrix
expression = pd.read_csv(expression_file)

# Read platform annotation
annotation = pd.read_csv(
    platform_file,
    sep="\t",
    skiprows=4070,
    comment="!",
    dtype=str,
    low_memory=False
)

# Keep non-control probes
annotation = annotation[
    annotation["ControlType"] == "0"
].copy()

# Keep required annotation columns
annotation = annotation[["ID", "GeneName", "Description"]]

# Match probe IDs
expression["ID_REF"] = expression["ID_REF"].astype(str)
annotation["ID"] = annotation["ID"].astype(str)

mapped = expression.merge(
    annotation,
    left_on="ID_REF",
    right_on="ID",
    how="left"
)

# Report mapping coverage
print("Total probes:", len(expression))
print("Mapped probes:", mapped["GeneName"].notna().sum())
print("Unmapped probes:", mapped["GeneName"].isna().sum())
print("Unique gene annotations:", mapped["GeneName"].nunique())

# Save mapped probe-level matrix
output = Path("results/GSE90564_probe_gene_mapped.csv")
mapped.to_csv(output, index=False)

print("Saved:", output)
