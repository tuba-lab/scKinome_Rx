
import pandas as pd
import numpy as np
from pathlib import Path

input_file = Path("results/GSE90564_75th_percentile_normalized.csv")
output_file = Path("results/GSE90564_75th_percentile_log2.csv")

# Read normalized expression matrix
df = pd.read_csv(input_file)

# Keep probe IDs separate
probe_ids = df["ID_REF"]

# Log2-transform expression values
expression = df.drop(columns=["ID_REF"])
log_expression = np.log2(expression)

# Reconstruct matrix
result = pd.concat([probe_ids, log_expression], axis=1)

# Save output
result.to_csv(output_file, index=False)

print("Log2 transformation completed.")
print("Dimensions:", result.shape)
print("Minimum:", result.drop(columns="ID_REF").min().min())
print("Maximum:", result.drop(columns="ID_REF").max().max())
print("Missing values:", result.isna().sum().sum())
print("Saved:", output_file)
