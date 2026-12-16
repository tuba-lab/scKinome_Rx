
from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns

ROOT = Path(__file__).resolve().parents[2]

RESULTS = ROOT / "results" / "GSE206242_DESeq2"
OUTPUT = RESULTS / "QC"

OUTPUT.mkdir(parents=True, exist_ok=True)

# Load normalized counts
counts = pd.read_csv(
    RESULTS / "GSE206242_normalized_counts.csv",
    index_col=0).T

print("Normalized count matrix:")
print(counts.shape)
print(counts.head())

# Sample groups
groups = {
    "SUM159_Parental_1": "Parental",
    "SUM159_Resistant_1": "Resistant",
    "SUM159_Parental_2": "Parental",
    "SUM159_Resistant_2": "Resistant"
}

missing = [s for s in groups if s not in counts.index]
if missing:
    raise ValueError(f"Missing samples: {missing}")

# Library size / total normalized expression
library_sizes = counts.sum(axis=1)

print("\nNormalized expression totals:")
print(library_sizes)

# Save sample summary
summary = pd.DataFrame({
    "Sample": counts.index,
    "Condition": [groups[s] for s in counts.index],
    "Total_normalized_expression": library_sizes.values,
    "Detected_genes": (counts > 0).sum(axis=1).values
})

summary.to_csv(OUTPUT / "sample_QC_summary.csv", index=False)

# Log transform
log_counts = np.log2(counts + 1)

# Sample correlation
correlation = log_counts.T.corr(method="pearson")

print("\nSample correlation:")
print(correlation)

correlation.to_csv(
    OUTPUT / "sample_correlation.csv"
)

plt.figure(figsize=(7, 6))
sns.heatmap(
    correlation,
    annot=True,
    cmap="vlag",
    vmin=-1,
    vmax=1,
    square=True
)
plt.title("GSE206242 Sample Correlation")
plt.tight_layout()
plt.savefig(OUTPUT / "sample_correlation_heatmap.png", dpi=300)
plt.close()

# PCA
from sklearn.decomposition import PCA

X = log_counts

pca = PCA(n_components=2)
coordinates = pca.fit_transform(X)

pca_df = pd.DataFrame(
    coordinates,
    columns=["PC1", "PC2"],
    index=X.index
)

pca_df["Condition"] = [
    groups[s] for s in pca_df.index
]

print("\nPCA coordinates:")
print(pca_df)

print("\nExplained variance:")
print(pca.explained_variance_ratio_)

pca_df.to_csv(OUTPUT / "PCA_coordinates.csv")

plt.figure(figsize=(7, 6))

for condition in ["Parental", "Resistant"]:
    subset = pca_df[pca_df["Condition"] == condition]

    plt.scatter(
        subset["PC1"],
        subset["PC2"],
        label=condition,
        s=100
    )

    for sample, row in subset.iterrows():
        plt.annotate(
            sample,
            (row["PC1"], row["PC2"]),
            fontsize=8
        )

plt.xlabel("PC1")
plt.ylabel("PC2")
plt.title("GSE206242 PCA")
plt.legend()
plt.tight_layout()

plt.savefig(OUTPUT / "PCA_plot.png", dpi=300)
plt.close()

print("\nQC completed.")
print("Results saved to:", OUTPUT)

