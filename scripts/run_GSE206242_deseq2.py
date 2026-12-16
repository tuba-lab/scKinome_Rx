from pathlib import Path
import warnings
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

# GSE206242: SUM159 parental vs paclitaxel-resistant
# Run from the project root:
# python .\\scripts\\scripts\\run_GSE206242_deseq2.py
#
# Only two biological replicates per group are available.
# Treat the results as exploratory.

ROOT = Path(__file__).resolve().parents[2]
INPUT = ROOT / "results" / "GSE206242_gene_count_matrix.csv"
OUT = ROOT / "results" / "GSE206242_DESeq2"
OUT.mkdir(parents=True, exist_ok=True)

samples = [
    "SUM159_Parental_1",
    "SUM159_Resistant_1",
    "SUM159_Parental_2",
    "SUM159_Resistant_2",
]

if not INPUT.exists():
    raise FileNotFoundError(f"Count matrix not found: {INPUT}")

# Load genes x samples, then transpose to samples x genes.
raw = pd.read_csv(INPUT, index_col=0)
if raw.index.has_duplicates:
    raise ValueError("Duplicate gene identifiers found.")

missing = [s for s in samples if s not in raw.columns]
if missing:
    raise ValueError(f"Missing expected samples: {missing}")

counts = raw[samples].T.apply(pd.to_numeric, errors="raise")

if counts.isna().any().any():
    raise ValueError("Missing values found.")
if (counts < 0).any().any():
    raise ValueError("Negative counts found.")
if not np.equal(np.mod(counts.to_numpy(), 1), 0).all():
    raise ValueError("Non-integer counts found; raw integer counts are required.")

counts = counts.astype("int64")
all_zero = counts.columns[counts.sum(axis=0) == 0]
counts = counts.drop(columns=all_zero)

metadata = pd.DataFrame(
    {"condition": ["Parental", "Resistant", "Parental", "Resistant"]},
    index=samples,
)
metadata.index.name = "sample"
metadata["condition"] = pd.Categorical(
    metadata["condition"],
    categories=["Parental", "Resistant"],
)

metadata.to_csv(OUT / "GSE206242_sample_metadata_used.csv")

print("Counts shape (samples x genes):", counts.shape)
print("All-zero genes removed:", len(all_zero))
print("\nMetadata:")
print(metadata)

print("\nFitting PyDESeq2 model: design = ~condition")
dds = DeseqDataSet(
    counts=counts,
    metadata=metadata,
    design="~condition",
    refit_cooks=True,
    n_cpus=1,
)
dds.deseq2()

# Save size factors and normalised counts.
try:
    sf = pd.Series(
        np.asarray(dds.obsm["size_factors"]).reshape(-1),
        index=counts.index,
        name="size_factor",
    )
    sf.to_csv(OUT / "GSE206242_size_factors.csv")
except Exception as exc:
    warnings.warn(f"Could not export size factors: {exc}")

try:
    norm = pd.DataFrame(
        np.asarray(dds.layers["normed_counts"]),
        index=counts.index,
        columns=counts.columns,
    )
    norm.T.to_csv(OUT / "GSE206242_normalized_counts.csv")
except Exception as exc:
    warnings.warn(f"Could not export normalized counts: {exc}")

print("\nEstimating contrast: Resistant vs Parental")
stats = DeseqStats(
    dds,
    contrast=["condition", "Resistant", "Parental"],
    n_cpus=1,
)
stats.summary()

results = stats.results_df.copy()
results.index.name = "Gene"
results = results.reset_index()
results.to_csv(OUT / "GSE206242_DESeq2_all_genes.csv", index=False)

if "padj" in results.columns:
    sig = results.loc[results["padj"].notna() & (results["padj"] < 0.05)].copy()
    sig.to_csv(OUT / "GSE206242_DESeq2_FDR_below_0.05.csv", index=False)
else:
    sig = pd.DataFrame()

if {"baseMean", "log2FoldChange"}.issubset(results.columns):
    plot = results.replace([np.inf, -np.inf], np.nan).dropna(
        subset=["baseMean", "log2FoldChange"]
    )
    plt.figure(figsize=(8, 6))
    plt.scatter(
        np.log10(plot["baseMean"].clip(lower=1e-8)),
        plot["log2FoldChange"],
        s=8,
        alpha=0.45,
    )
    plt.axhline(0, linestyle="--", linewidth=1)
    plt.xlabel("log10(baseMean)")
    plt.ylabel("log2 fold change (Resistant / Parental)")
    plt.title("GSE206242 MA-style plot")
    plt.tight_layout()
    plt.savefig(OUT / "GSE206242_MA_style_plot.png", dpi=300)
    plt.close()

print("\n================ SUMMARY ================")
print("Genes tested:", len(results))
print("Genes with adjusted p-values:", int(results["padj"].notna().sum()))
print("Genes with FDR < 0.05:", len(sig))
print("Output folder:", OUT)
print("\nTop 15 genes by adjusted p-value:")
print(results.sort_values("padj", na_position="last").head(15).to_string(index=False))

print("\nCAUTION: n=2 biological replicates per condition. Interpret results cautiously.")
