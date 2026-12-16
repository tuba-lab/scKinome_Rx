
import pandas as pd
from pathlib import Path

# Input
input_file = Path("results/GSE90564_probe_gene_mapped.csv")

# Output
output_file = Path("results/GSE90564_gene_level_expression.csv")

# Read mapped data
df = pd.read_csv(input_file)

# Identify sample columns
sample_columns = [
    col for col in df.columns
    if col not in ["ID_REF", "ID", "GeneName", "Description"]
]

# Remove missing or empty gene annotations
df["GeneName"] = df["GeneName"].fillna("").str.strip()
df = df[df["GeneName"] != ""].copy()

# Aggregate multiple probes using median expression
gene_expression = (
    df.groupby("GeneName")[sample_columns]
    .median()
    .reset_index()
)

# Save gene-level matrix
gene_expression.to_csv(output_file, index=False)

# Summary
print("Gene-level aggregation completed.")
print("Unique genes:", gene_expression.shape[0])
print("Samples:", len(sample_columns))
print("Matrix dimensions:", gene_expression.shape)
print("Missing values:", gene_expression.isna().sum().sum())
print("Saved:", output_file)
