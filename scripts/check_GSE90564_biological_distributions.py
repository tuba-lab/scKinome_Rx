
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

file_path = "results/GSE90564_biological_expression_matrix.csv"

df = pd.read_csv(file_path)

annotation_columns = [
    "FeatureNum", "ProbeName", "GB_ACC", "ControlType",
    "accessions", "GeneName", "Description",
    "chr_coord", "SEQUENCE", "SPOT_ID"
]

sample_columns = [
    col for col in df.columns
    if col not in annotation_columns
]

expression = df[sample_columns].apply(
    pd.to_numeric, errors="coerce"
)

# Check signal values
print("\nBIOLOGICAL EXPRESSION DISTRIBUTION")
print("=" * 65)

print("Features:", expression.shape[0])
print("Samples:", expression.shape[1])
print("Missing values:", expression.isna().sum().sum())
print("Zero values:", (expression == 0).sum().sum())
print("Negative values:", (expression < 0).sum().sum())

# Sample-wise summary
summary = expression.describe().T

summary["Median"] = expression.median()
summary["Q1"] = expression.quantile(0.25)
summary["Q3"] = expression.quantile(0.75)

summary.to_csv(
    "results/GSE90564_biological_sample_distribution.csv"
)

print("\nSAMPLE DISTRIBUTION SUMMARY")
print("=" * 65)

print(
    summary[
        ["mean", "std", "min", "Q1",
         "Median", "Q3", "max"]
    ].round(3).to_string()
)

# Log2 transformation for visualization
if (expression <= 0).any().any():
    raise ValueError(
        "Non-positive values found. Investigate before log2."
    )

log_expression = np.log2(expression)

# Boxplot
plt.figure(figsize=(15, 6))
plt.boxplot(
    [log_expression[col].dropna() for col in sample_columns],
    showfliers=False
)
plt.xticks(
    range(1, len(sample_columns) + 1),
    sample_columns,
    rotation=90,
    fontsize=7
)
plt.ylabel("log2(gProcessedSignal)")
plt.title("GSE90564 Biological Feature Distributions")
plt.tight_layout()

plt.savefig(
    "results/GSE90564_biological_log2_boxplots.png",
    dpi=300
)
plt.close()

# Sample medians
plt.figure(figsize=(14, 5))
plt.bar(
    sample_columns,
    log_expression.median()
)
plt.xticks(rotation=90, fontsize=7)
plt.ylabel("Median log2 signal")
plt.title("Median Expression by Sample")
plt.tight_layout()

plt.savefig(
    "results/GSE90564_biological_sample_medians.png",
    dpi=300
)
plt.close()

print("\nSaved:")
print("results/GSE90564_biological_sample_distribution.csv")
print("results/GSE90564_biological_log2_boxplots.png")
print("results/GSE90564_biological_sample_medians.png")

print("\nDistribution inspection completed.")
