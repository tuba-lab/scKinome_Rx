
import scanpy as sc
import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path

# Load dataset
adata = sc.read_h5ad("data/GSE163836_normalized.h5ad")

# Keep the two comparison groups
adata = adata[
    adata.obs["group"].isin(["FCIBC02", "FCIBC02PR"])
].copy()

# Create output folder
output_dir = Path("results/qc_comparison")
output_dir.mkdir(parents=True, exist_ok=True)

# QC measurements
qc_columns = [
    "total_counts",
    "n_genes_by_counts",
    "pct_counts_mt"
]

# Summary statistics
summary = adata.obs.groupby("group")[qc_columns].describe()
summary.to_csv(output_dir / "qc_summary_statistics.csv")

print("QC summary:")
print(summary.round(2))

# Create individual boxplots
for column in qc_columns:
    plt.figure(figsize=(7, 5))

    data = [
        adata.obs.loc[
            adata.obs["group"] == group, column
        ].values
        for group in ["FCIBC02", "FCIBC02PR"]
    ]

    plt.boxplot(
        data,
        tick_labels=["Parental", "Resistant"],
        showfliers=False
    )

    plt.title(f"{column} distribution")
    plt.ylabel(column)
    plt.tight_layout()

    plt.savefig(
        output_dir / f"{column}_boxplot.png",
        dpi=300
    )

    plt.close()

print("\nQC plots saved in:", output_dir)
