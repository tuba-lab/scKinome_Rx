
from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt
import numpy as np

# Project directory
ROOT = Path(__file__).resolve().parents[1]

INPUT_FILE = (
    ROOT / "results" / "GSE206242_DESeq2"
    / "GSE206242_normalized_counts.csv"
)

OUTPUT_DIR = ROOT / "results" / "GSE206242_signature_visualizations"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

GENES = ["CDK4", "DUSP4", "JUN", "CDK6", "DUSP1", "FOS"]

# Load normalized expression
df = pd.read_csv(INPUT_FILE)

data = df[df["Gene"].isin(GENES)].copy()
data = data.set_index("Gene").loc[GENES]

samples = [
    "SUM159_Parental_1",
    "SUM159_Resistant_1",
    "SUM159_Parental_2",
    "SUM159_Resistant_2"
]

# Save replicate-level values
data[samples].to_csv(
    OUTPUT_DIR / "six_gene_replicate_expression.csv"
)

# ---------------------------------------
# 1. Individual gene expression plots
# ---------------------------------------

fig, axes = plt.subplots(2, 3, figsize=(14, 8))
axes = axes.flatten()

sample_labels = ["Parental 1", "Resistant 1",
                 "Parental 2", "Resistant 2"]

for i, gene in enumerate(GENES):
    values = data.loc[gene, samples].values.astype(float)

    axes[i].bar(sample_labels, values)
    axes[i].set_title(gene)
    axes[i].set_ylabel("Normalized expression")
    axes[i].tick_params(axis="x", rotation=35)

fig.suptitle(
    "GSE206242: Six-Gene Expression Across Biological Replicates"
)

plt.tight_layout()

plt.savefig(
    OUTPUT_DIR / "six_gene_expression_barplots.png",
    dpi=300,
    bbox_inches="tight"
)

plt.close()

# ---------------------------------------
# 2. Log2 expression heatmap
# ---------------------------------------

log_data = np.log2(data[samples].astype(float) + 1)

# Row-wise z-score for visual comparison
row_mean = log_data.mean(axis=1)
row_std = log_data.std(axis=1).replace(0, 1)

z_data = log_data.sub(row_mean, axis=0).div(row_std, axis=0)

fig, ax = plt.subplots(figsize=(9, 6))

im = ax.imshow(z_data.values, aspect="auto", cmap="RdBu_r")

ax.set_xticks(range(len(samples)))
ax.set_xticklabels(sample_labels, rotation=30)

ax.set_yticks(range(len(GENES)))
ax.set_yticklabels(GENES)

ax.set_title("GSE206242: Six-Gene Expression Heatmap")
ax.set_xlabel("Samples")
ax.set_ylabel("Genes")

plt.colorbar(im, ax=ax, label="Row-wise Z-score")

plt.tight_layout()

plt.savefig(
    OUTPUT_DIR / "six_gene_expression_heatmap.png",
    dpi=300,
    bbox_inches="tight"
)

plt.close()

print("\nVisualization completed successfully!")
print("Results saved in:", OUTPUT_DIR)
print("\nSaved files:")
for file in OUTPUT_DIR.iterdir():
    print(file.name)
