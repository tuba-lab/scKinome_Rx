
from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

# ==========================================
# GSE206242: Differential Expression Analysis
# SUM159 Parental vs Paclitaxel Resistant
# ==========================================

# Project root
ROOT = Path(__file__).resolve().parents[2]

# Input and output
input_file = ROOT / "results" / "GSE206242_gene_count_matrix.csv"
output_dir = ROOT / "results" / "GSE206242_DESeq2"
output_dir.mkdir(parents=True, exist_ok=True)

# Expected sample order
samples = [
    "SUM159_Parental_1",
    "SUM159_Resistant_1",
    "SUM159_Parental_2",
    "SUM159_Resistant_2"
]

print("Loading GSE206242 count matrix...")

# Load count matrix: genes x samples
# Remove HTSeq summary categories; these are not genes
# Load count matrix: genes x samples
raw_counts = pd.read_csv(input_file, index_col=0)

print("Original matrix shape:", raw_counts.shape)

# Remove HTSeq summary categories; these are not genes
# Load count matrix: genes x samples
raw_counts = pd.read_csv(input_file, index_col=0)

print("Original matrix shape:", raw_counts.shape)

# Remove HTSeq summary categories; these are not genes
raw_counts = raw_counts.loc[
    ~raw_counts.index.astype(str).str.startswith("__")
].copy()

print("After removing HTSeq summary categories:", raw_counts.shape)

print("After removing HTSeq summary categories:", raw_counts.shape)

# Check gene identifiers
if raw_counts.index.has_duplicates:
    raise ValueError("Duplicate gene identifiers detected.")

# Check sample names
missing = [s for s in samples if s not in raw_counts.columns]
if missing:
    raise ValueError(f"Missing samples: {missing}")

# PyDESeq2 requires samples x genes
counts = raw_counts[samples].T.copy()

# Validate raw counts
counts = counts.apply(pd.to_numeric, errors="raise")

if counts.isna().any().any():
    raise ValueError("Missing values found.")

if (counts < 0).any().any():
    raise ValueError("Negative counts found.")

if not np.equal(np.mod(counts.to_numpy(), 1), 0).all():
    raise ValueError("Counts must be integers.")

counts = counts.astype("int64")

# Remove genes with zero counts in all samples
counts = counts.loc[:, counts.sum(axis=0) > 0]

print("Count matrix shape:", counts.shape)

# ==========================================
# Sample metadata
# ==========================================

metadata = pd.DataFrame(
    {
        "condition": [
            "Parental",
            "Resistant",
            "Parental",
            "Resistant"
        ]
    },
    index=samples
)

metadata["condition"] = pd.Categorical(
    metadata["condition"],
    categories=["Parental", "Resistant"]
)

metadata.to_csv(output_dir / "sample_metadata.csv")

print("\nSample metadata:")
print(metadata)

# ==========================================
# Differential expression analysis
# ==========================================

print("\nStarting PyDESeq2 analysis...")

dds = DeseqDataSet(
    counts=counts,
    metadata=metadata,
    design="~condition",
    refit_cooks=True,
    n_cpus=1
)

dds.deseq2()

print("\nDESeq2 model fitted successfully.")

# ==========================================
# Differential expression contrast
# ==========================================

stats = DeseqStats(
    dds,
    contrast=["condition", "Resistant", "Parental"],
    n_cpus=1
)

stats.summary()

results = stats.results_df.copy()
results.index.name = "Gene"
results = results.reset_index()

# Save all gene results
results.to_csv(
    output_dir / "GSE206242_DESeq2_all_genes.csv",
    index=False
)

# Save statistically significant genes
significant = results[
    results["padj"].notna() &
    (results["padj"] < 0.05)
].copy()

significant.to_csv(
    output_dir / "GSE206242_DESeq2_significant_genes.csv",
    index=False
)

# ==========================================
# Save normalised counts
# ==========================================

normalized_counts = pd.DataFrame(
    np.asarray(dds.layers["normed_counts"]),
    index=counts.index,
    columns=counts.columns
)

normalized_counts.T.to_csv(
    output_dir / "GSE206242_normalized_counts.csv"
)

# ==========================================
# MA-style plot
# ==========================================

plot_data = results.dropna(
    subset=["baseMean", "log2FoldChange"]
).copy()

plt.figure(figsize=(8, 6))

plt.scatter(
    np.log10(plot_data["baseMean"].clip(lower=1e-8)),
    plot_data["log2FoldChange"],
    s=8,
    alpha=0.5
)

plt.axhline(0, linestyle="--", linewidth=1)

plt.xlabel("log10 Mean Expression")
plt.ylabel("log2 Fold Change (Resistant / Parental)")
plt.title("GSE206242 Differential Expression")

plt.tight_layout()

plt.savefig(
    output_dir / "GSE206242_MA_plot.png",
    dpi=300
)

plt.close()

# ==========================================
# Final summary
# ==========================================

print("\n========== ANALYSIS SUMMARY ==========")

print("Total genes tested:", len(results))
print(
    "Genes with adjusted p-values:",
    results["padj"].notna().sum()
)
print("Genes with FDR < 0.05:", len(significant))

print("\nTop 15 genes:")
print(
    results.sort_values(
        "padj",
        na_position="last"
    ).head(15).to_string(index=False)
)

print("\nResults saved in:")
print(output_dir)

print("\nIMPORTANT: Only two biological replicates per group.")
print("Treat findings as exploratory.")
