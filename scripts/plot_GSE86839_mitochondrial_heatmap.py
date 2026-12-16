
import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from pathlib import Path

# File paths
input_file = Path("results/GSE86839_limma/mitochondrial_gene_expression_matrix.csv")
output_folder = Path("results/GSE86839_limma")
output_file = output_folder / "GSE86839_mitochondrial_heatmap_clustered.png"

# Load expression data
df = pd.read_csv(input_file, index_col=0)
df = df.apply(pd.to_numeric, errors="coerce")
df = df.dropna(axis=0, how="all")

print("Expression matrix:", df.shape)
print("Samples:", list(df.columns))

# Standardise each gene across samples
df_scaled = df.sub(df.mean(axis=1), axis=0)
df_scaled = df_scaled.div(df.std(axis=1).replace(0, 1), axis=0)

# Define sample groups in the existing column order
groups = {
    "GSM2309234": "Naive",
    "GSM2309235": "Naive",
    "GSM2309236": "Acquired-resistant",
    "GSM2309237": "Acquired-resistant",
    "GSM2309238": "Acquired-resistant",
    "GSM2309239": "Residual",
    "GSM2309240": "Residual",
    "GSM2309241": "Residual"
}

# Check that sample names match
if set(df_scaled.columns) != set(groups.keys()):
    raise ValueError("Sample names do not match the expected eight samples.")

# Group annotation colours
palette = {
    "Naive": "green",
    "Acquired-resistant": "orange",
    "Residual": "purple"
}

sample_colors = pd.Series(
    [palette[groups[sample]] for sample in df_scaled.columns],
    index=df_scaled.columns,
    name="Sample group"
)

# Generate clustered heatmap
sns.set_theme(style="white")

g = sns.clustermap(
    df_scaled,
    row_cluster=True,
    col_cluster=False,
    col_colors=sample_colors,
    cmap="vlag",
    center=0,
    figsize=(12, 18),
    linewidths=0.2,
    yticklabels=True,
    xticklabels=True,
    cbar_kws={"label": "Z-score"},
    dendrogram_ratio=(0.12, 0.02)
)

g.ax_heatmap.set_title(
    "Mitochondrial Ribosomal Gene Expression - GSE86839",
    pad=25,
    fontsize=14
)

g.ax_heatmap.set_xlabel("Samples")
g.ax_heatmap.set_ylabel("Mitochondrial ribosomal genes")
g.ax_heatmap.set_xticklabels(
    g.ax_heatmap.get_xticklabels(),
    rotation=45,
    ha="right"
)

# Add group legend
legend_items = [
    Patch(facecolor=palette["Naive"], label="Naive"),
    Patch(facecolor=palette["Acquired-resistant"], label="Acquired-resistant"),
    Patch(facecolor=palette["Residual"], label="Residual")
]

g.ax_heatmap.legend(
    handles=legend_items,
    title="Sample groups",
    loc="upper left",
    bbox_to_anchor=(1.25, 1)
)

# Save figure
g.savefig(output_file, dpi=300, bbox_inches="tight")
plt.close("all")

print("\nClustered heatmap saved successfully!")
print(output_file)
