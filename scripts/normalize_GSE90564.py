
import pandas as pd
import numpy as np
from pathlib import Path

# File paths
input_file = Path("data/GSE90564_series_matrix.txt.gz")
platform_file = Path("data/GPL13607_platform_full.txt")
output_file = Path("results/GSE90564_75th_percentile_normalized.csv")

# Read expression matrix
expression = pd.read_csv(
    input_file,
    sep="\t",
    compression="gzip",
    comment="!"
)

# Read platform annotation
platform = pd.read_csv(
    platform_file,
    sep="\t",
    skiprows=4070,
    comment="!",
    dtype=str,
    low_memory=False
)

# Keep non-control probes
platform = platform[platform["ControlType"] == "0"]
valid_ids = set(platform["ID"])

# Select non-control probes
expression["ID_REF"] = expression["ID_REF"].astype(str)
non_control = expression[
    expression["ID_REF"].isin(valid_ids)
].copy()

sample_columns = [
    col for col in non_control.columns if col != "ID_REF"
]

# Calculate each sample's 75th percentile
p75 = non_control[sample_columns].quantile(0.75)

# Median reference percentile
reference_p75 = p75.median()

# Normalize each sample
normalized = non_control.copy()

for sample in sample_columns:
    normalized[sample] = (
        non_control[sample] / p75[sample]
    ) * reference_p75

# Save separate normalized matrix
output_file.parent.mkdir(parents=True, exist_ok=True)
normalized.to_csv(output_file, index=False)

print("Normalization completed.")
print("Reference P75:", round(reference_p75, 2))
print("Matrix dimensions:", normalized.shape)
print("Output:", output_file)
print("Normalized P75 values:")
print(normalized[sample_columns].quantile(0.75).round(2))
