
from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt
import numpy as np
import re

BASE_DIR = Path(__file__).resolve().parents[2]

INPUT_DIR = BASE_DIR / "results" / "GSE86839_limma" / "pathway_enrichment"
OUTPUT_DIR = INPUT_DIR / "dotplots"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

comparisons = {
    "acquired_up": "Acquired-resistant: Upregulated genes",
    "acquired_down": "Acquired-resistant: Downregulated genes",
    "residual_up": "Residual: Upregulated genes",
    "residual_down": "Residual: Downregulated genes",
}


def find_column(df, wanted_name):
    """Find a column despite spaces, hyphens or underscores."""
    normalise = lambda x: re.sub(r"[^a-z0-9]", "", x.lower())

    for col in df.columns:
        if normalise(str(col)) == normalise(wanted_name):
            return col

    return None


def count_genes(value):
    """Count genes listed in the Enrichr Genes column."""
    if pd.isna(value) or str(value).strip() == "":
        return 0

    genes = re.split(r"[;,]", str(value))
    return len([gene for gene in genes if gene.strip()])


for name, plot_title in comparisons.items():

    input_file = INPUT_DIR / f"{name}_GO_BP_significant.csv"
    gene_file = INPUT_DIR / f"{name}_genes.csv"

    if not input_file.exists():
        print(f"File not found: {input_file.name}")
        continue

    df = pd.read_csv(input_file)

    if df.empty:
        print(f"No significant pathways for {name}. Skipping.")
        continue

    # Find the actual GSEApy column names
    term_col = find_column(df, "Term")
    p_col = find_column(df, "Adjusted P-value")
    genes_col = find_column(df, "Genes")

    if not term_col or not p_col or not genes_col:
        print(f"Required columns missing in {input_file.name}")
        print("Available columns:", list(df.columns))
        continue

    df[p_col] = pd.to_numeric(df[p_col], errors="coerce")
    df = df.dropna(subset=[p_col])
    df = df[df[p_col] > 0].copy()

    if df.empty:
        print(f"No valid pathways for {name}.")
        continue

    # Number of overlapping genes in each pathway
    df["GeneCount"] = df[genes_col].apply(count_genes)

    # Read the original input gene list to calculate GeneRatio
    if gene_file.exists():
        input_genes = pd.read_csv(gene_file)
        input_gene_count = len(input_genes)
    else:
        input_gene_count = 0

    if input_gene_count > 0:
        df["GeneRatio"] = df["GeneCount"] / input_gene_count
    else:
        print(f"Could not find input gene list: {gene_file.name}")
        print("Using gene count for the x-axis instead.")
        df["GeneRatio"] = df["GeneCount"]

    # Statistical significance
    df["Significance"] = -np.log10(df[p_col])

    # Select 15 most significant pathways
    df = df.sort_values(p_col).head(15).copy()

    # Reverse order so the most significant pathway appears at the top
    df = df.sort_values(p_col, ascending=False).reset_index(drop=True)

    fig, ax = plt.subplots(figsize=(12, 8))

    scatter = ax.scatter(
        df["GeneRatio"],
        range(len(df)),
        s=df["GeneCount"] * 12 + 25,
        c=df["Significance"],
        cmap="viridis",
        alpha=0.85,
        edgecolors="black",
        linewidths=0.4
    )

    ax.set_yticks(range(len(df)))
    ax.set_yticklabels(df[term_col], fontsize=9)

    if input_gene_count > 0:
        ax.set_xlabel("Gene Ratio (overlapping genes / input genes)")
    else:
        ax.set_xlabel("Number of overlapping genes")

    ax.set_ylabel("GO Biological Process")
    ax.set_title(plot_title, fontsize=13, weight="bold")

    colorbar = plt.colorbar(scatter, ax=ax)
    colorbar.set_label("-log10(Adjusted P-value)")

    ax.grid(axis="x", linestyle="--", alpha=0.3)
    ax.set_axisbelow(True)

    plt.tight_layout()

    output_file = OUTPUT_DIR / f"{name}_GO_dotplot.png"
    plt.savefig(output_file, dpi=300, bbox_inches="tight")
    plt.close()

    print(f"Saved: {output_file.name}")

print("\nDot plot generation finished.")
print(f"Output folder: {OUTPUT_DIR}")
