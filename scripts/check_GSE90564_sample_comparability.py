import gzip
import pandas as pd
import numpy as np

file_path = "data/GSE90564_series_matrix.txt.gz"

print("=" * 65)
print("GSE90564 SAMPLE COMPARABILITY AUDIT")
print("=" * 65)

# Read expression matrix
with gzip.open(file_path, "rt", encoding="utf-8") as f:
    lines = f.readlines()

start = next(i for i, line in enumerate(lines)
              if "!series_matrix_table_begin" in line)

end = next(i for i, line in enumerate(lines)
            if "!series_matrix_table_end" in line)

matrix = pd.read_csv(
    file_path,
    compression="gzip",
    sep="\t",
    skiprows=start + 1,
    nrows=end - start - 2
)

# First column = probe ID
matrix = matrix.set_index("ID_REF")

# Convert expression columns to numeric
matrix = matrix.apply(pd.to_numeric, errors="coerce")

# Sample-level statistics
summary = pd.DataFrame({
    "Mean": matrix.mean(),
    "Median": matrix.median(),
    "SD": matrix.std(),
    "Min": matrix.min(),
    "Max": matrix.max(),
    "Q25": matrix.quantile(0.25),
    "Q75": matrix.quantile(0.75)
})

print("\n--- SAMPLE DISTRIBUTION SUMMARY ---")
print(summary.round(2).to_string())

# Save output
summary.to_csv("results/GSE90564_sample_comparability.csv")

print("\nSaved: results/GSE90564_sample_comparability.csv")
print("\nAudit completed.")