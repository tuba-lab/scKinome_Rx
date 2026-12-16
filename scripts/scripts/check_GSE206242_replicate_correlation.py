
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from sklearn.decomposition import PCA


# --------------------------------------------------
# 1. Set project paths
# --------------------------------------------------

ROOT = Path(__file__).resolve().parents[2]

INPUT_FILE = (
    ROOT / "results" / "GSE206242_DESeq2"
    / "GSE206242_normalized_counts.csv"
)

OUTPUT_DIR = ROOT / "results" / "GSE206242_replicate_QC"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)


# --------------------------------------------------
# 2. Load normalized expression data
# --------------------------------------------------

print("Loading normalized gene expression data...")

data = pd.read_csv(INPUT_FILE, index_col=0)

print("Original data shape:", data.shape)
print("Samples:", list(data.index))


# --------------------------------------------------
# 3. Log2 transformation
# --------------------------------------------------

log_data = np.log2(data + 1)

# Remove genes with no variation across samples
log_data = log_data.loc[:, log_data.std(axis=0) > 0]

print("Data shape after removing zero-variance genes:", log_data.shape)


# --------------------------------------------------
# 4. Calculate sample correlation
# --------------------------------------------------

print("\nCalculating sample correlations...")

correlation = log_data.corr(method="pearson")

correlation.to_csv(
    OUTPUT_DIR / "GSE206242_sample_correlation.csv"
)

print(correlation.round(3))


# --------------------------------------------------
# 5. Plot correlation heatmap
# --------------------------------------------------

fig, ax = plt.subplots(figsize=(7, 6))

image = ax.imshow(
    correlation,
    cmap="coolwarm",
    vmin=-1,
    vmax=1
)

ax.set_xticks(range(len(correlation.columns)))
ax.set_xticklabels(correlation.columns, rotation=45, ha="right")

ax.set_yticks(range(len(correlation.index)))
ax.set_yticklabels(correlation.index)

for i in range(len(correlation)):
    for j in range(len(correlation)):
        ax.text(
            j, i,
            f"{correlation.iloc[i, j]:.2f}",
            ha="center",
            va="center"
        )

ax.set_title("GSE206242 Sample Correlation")
fig.colorbar(image, ax=ax, label="Pearson correlation")

plt.tight_layout()

plt.savefig(
    OUTPUT_DIR / "GSE206242_sample_correlation_heatmap.png",
    dpi=300
)

plt.close()


# --------------------------------------------------
# 6. Perform PCA
# --------------------------------------------------

print("\nPerforming PCA...")

pca = PCA(n_components=2)

pca = PCA(n_components=2)

pca = PCA(n_components=2)

# Transpose: samples become rows and genes become columns
pca_result = pca.fit_transform(log_data.T)

pca_df = pd.DataFrame(
    pca_result,
    index=log_data.columns,
    columns=["PC1", "PC2"]
)

print("\nPCA coordinates:")
print(pca_df)

pca_df.to_csv(OUTPUT_DIR / "GSE206242_PCA_coordinates.csv")
pca_df.to_csv(OUTPUT_DIR / "GSE206242_PCA_coordinates.csv")

# Assign sample groups based on sample names
groups = [
    "Parental" if "Parental" in sample else "Resistant"
    for sample in pca_df.index
]

fig, ax = plt.subplots(figsize=(7, 6))

for group in ["Parental", "Resistant"]:
    selected = pca_df.loc[
        [g == group for g in groups]
    ]

    ax.scatter(
        selected["PC1"],
        selected["PC2"],
        label=group,
        s=100
    )

    for sample, row in selected.iterrows():
        ax.annotate(
            sample,
            (row["PC1"], row["PC2"]),
            xytext=(5, 5),
            textcoords="offset points"
        )

variance = pca.explained_variance_ratio_ * 100

ax.set_xlabel(f"PC1 ({variance[0]:.2f}% variance)")
ax.set_ylabel(f"PC2 ({variance[1]:.2f}% variance)")
ax.set_title("PCA of GSE206242 Samples")
ax.legend()

plt.tight_layout()

plt.savefig(
    OUTPUT_DIR / "GSE206242_PCA.png",
    dpi=300
)

plt.close()


# --------------------------------------------------
# 7. Finish
# --------------------------------------------------

print("\nReplicate QC analysis completed!")
print("Output folder:", OUTPUT_DIR)
print("Files generated:")
for file in OUTPUT_DIR.iterdir():
    print("-", file.name)
