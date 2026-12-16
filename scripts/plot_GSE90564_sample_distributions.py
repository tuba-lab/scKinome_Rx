import gzip
import pandas as pd
import numpy as np
import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt

# --------------------------------------------------
# FILE PATHS
# --------------------------------------------------

expression_file = "data/GSE90564_series_matrix.txt.gz"
metadata_file = "results/GSE90564_sample_metadata_clean.csv"

output_file = "results/GSE90564_sample_boxplots.png"

# --------------------------------------------------
# LOAD EXPRESSION MATRIX
# --------------------------------------------------

print("Loading expression matrix...")

with gzip.open(expression_file, "rt", encoding="utf-8") as f:
    lines = f.readlines()

start = next(
    i for i, line in enumerate(lines)
    if "!series_matrix_table_begin" in line
)

end = next(
    i for i, line in enumerate(lines)
    if "!series_matrix_table_end" in line
)

expression = pd.read_csv(
    expression_file,
    compression="gzip",
    sep="\t",
    skiprows=start + 1,
    nrows=end - start - 2
)

expression = expression.set_index("ID_REF")
expression = expression.apply(pd.to_numeric, errors="coerce")

# --------------------------------------------------
# LOAD METADATA
# --------------------------------------------------

metadata = pd.read_csv(metadata_file)

# --------------------------------------------------
# MATCH SAMPLE ORDER
# --------------------------------------------------

sample_ids = metadata["GEO_ID"].str.replace('"', '', regex=False)

expression = expression[sample_ids.tolist()]

# --------------------------------------------------
# LOG2 TRANSFORMATION FOR VISUALIZATION
# --------------------------------------------------

log_expression = np.log2(expression + 1)

# --------------------------------------------------
# CREATE BOXPLOT
# --------------------------------------------------

labels = (
    metadata["Cell_Line"]
    + "\n"
    + metadata["Group"]
    + " "
    + metadata["Replicate_Corrected"].astype(str)
)

plt.figure(figsize=(20, 8))

plt.boxplot(
    [log_expression.iloc[:, i].dropna().values
     for i in range(log_expression.shape[1])],
    showfliers=False
)

plt.xticks(
    range(1, len(labels) + 1),
    labels,
    rotation=90,
    fontsize=8
)

plt.ylabel("log2(Expression + 1)")
plt.title("GSE90564 Expression Distribution Across All Samples")
plt.tight_layout()

plt.savefig(output_file, dpi=300)
plt.close()

print("\nPlot successfully generated.")
print(f"Saved to: {output_file}")