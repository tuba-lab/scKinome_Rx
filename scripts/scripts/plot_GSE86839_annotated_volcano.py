
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path
from adjustText import adjust_text

# ==========================================
# 1. FILE PATHS
# ==========================================

base = Path("results/GSE86839_limma")

output_folder = base / "volcano_plots"
output_folder.mkdir(parents=True, exist_ok=True)

# ==========================================
# 2. SELECTED GENES
# ==========================================

kinase_genes = [
    "CDK4", "CDK6", "DUSP1",
    "DUSP4", "FOS", "JUN"
]

mito_genes = [
    "MRPL37", "MRPL11", "MRPL57",
    "MRPS33", "MRPS25", "MRPL4"
]

highlight_genes = set(kinase_genes + mito_genes)

# ==========================================
# 3. VOLCANO PLOT FUNCTION
# ==========================================

def make_annotated_volcano(filename, title, output_name):

    print("\nProcessing:", title)

    # Read differential expression results
    df = pd.read_csv(base / filename)

    # Check required columns
    required_columns = ["logFC", "adj.P.Val", "GeneSymbol"]

    for col in required_columns:
        if col not in df.columns:
            raise ValueError(
                f"Missing column: {col}. "
                f"Available columns: {df.columns.tolist()}"
            )

    # Convert columns to appropriate data types
    df["logFC"] = pd.to_numeric(df["logFC"], errors="coerce")
    df["adj.P.Val"] = pd.to_numeric(
        df["adj.P.Val"], errors="coerce"
    )

    df["GeneSymbol"] = (
        df["GeneSymbol"]
        .fillna("")
        .astype(str)
        .str.strip()
    )

    # Remove missing values
    df = df.dropna(
        subset=["logFC", "adj.P.Val"]
    ).copy()

    # Keep adjusted p-values within valid range
    df["adj.P.Val"] = df["adj.P.Val"].clip(
        lower=1e-300,
        upper=1
    )

    # Calculate -log10 adjusted p-value
    df["neg_log10_FDR"] = -np.log10(df["adj.P.Val"])

    # ==========================================
    # 4. CLASSIFY SIGNIFICANCE
    # ==========================================

    df["Category"] = "Not significant"

    df.loc[
        (df["adj.P.Val"] < 0.05) &
        (df["logFC"] > 0),
        "Category"
    ] = "Significantly upregulated"

    df.loc[
        (df["adj.P.Val"] < 0.05) &
        (df["logFC"] < 0),
        "Category"
    ] = "Significantly downregulated"

    # ==========================================
    # 5. CREATE FIGURE
    # ==========================================

    fig, ax = plt.subplots(figsize=(13, 9))

    colors = {
        "Not significant": "lightgrey",
        "Significantly upregulated": "tomato",
        "Significantly downregulated": "royalblue"
    }

    for category, color in colors.items():

        subset = df[df["Category"] == category]

        ax.scatter(
            subset["logFC"],
            subset["neg_log10_FDR"],
            color=color,
            s=13,
            alpha=0.55,
            label=category,
            edgecolors="none"
        )

    # Significance threshold
    ax.axhline(
        -np.log10(0.05),
        color="black",
        linestyle="--",
        linewidth=1
    )

    # Zero fold-change line
    ax.axvline(
        0,
        color="black",
        linestyle="-",
        linewidth=0.8
    )

    # ==========================================
    # 6. SELECT HIGHLIGHTED GENES
    # ==========================================

    selected = (
        df[df["GeneSymbol"].isin(highlight_genes)]
        .sort_values("adj.P.Val")
        .drop_duplicates(subset="GeneSymbol")
        .copy()
    )

    texts = []

    for _, row in selected.iterrows():

        gene = row["GeneSymbol"]

        # Different colours for gene categories
        if gene in kinase_genes:
            point_color = "darkgreen"
        else:
            point_color = "darkorange"

        # Highlight gene point
        ax.scatter(
            row["logFC"],
            row["neg_log10_FDR"],
            s=85,
            color=point_color,
            edgecolor="black",
            linewidth=0.8,
            zorder=5
        )

        # Add gene label
        texts.append(
            ax.text(
                row["logFC"],
                row["neg_log10_FDR"],
                gene,
                fontsize=9,
                fontweight="bold"
            )
        )

    # ==========================================
    # 7. AUTOMATIC LABEL ADJUSTMENT
    # ==========================================

    if texts:

        adjust_text(
            texts,
            ax=ax,
            arrowprops=dict(
                arrowstyle="-",
                color="black",
                lw=0.6
            ),
            force_text=(0.5, 0.8),
            force_static=(0.5, 0.8),
            expand=(1.2, 1.4),
            max_iter=500
        )

    # ==========================================
    # 8. TITLES AND FORMATTING
    # ==========================================

    ax.set_title(
        title,
        fontsize=16,
        fontweight="bold"
    )

    ax.set_xlabel(
        "log2 Fold Change",
        fontsize=13
    )

    ax.set_ylabel(
        "-log10 Adjusted P-value",
        fontsize=13
    )

    ax.legend(
        loc="upper right",
        fontsize=9,
        frameon=True
    )

    ax.grid(
        alpha=0.15
    )

    plt.tight_layout()

    # ==========================================
    # 9. SAVE HIGH-RESOLUTION FIGURE
    # ==========================================

    output_path = output_folder / output_name

    plt.savefig(
        output_path,
        dpi=300,
        bbox_inches="tight"
    )

    plt.close(fig)

    # ==========================================
    # 10. PRINT RESULTS
    # ==========================================

    significant_up = (
        df["Category"] == "Significantly upregulated"
    ).sum()

    significant_down = (
        df["Category"] == "Significantly downregulated"
    ).sum()

    print("\nSignificantly upregulated:", significant_up)
    print("Significantly downregulated:", significant_down)
    print("Total highlighted genes found:", len(selected))

    print("\nHighlighted gene results:")

    print(
        selected[
            ["GeneSymbol", "logFC", "adj.P.Val"]
        ].to_string(index=False)
    )

    # Save highlighted gene statistics
    stats_file = output_folder / (
        output_name.replace(".png", "_gene_statistics.csv")
    )

    selected[
        ["GeneSymbol", "logFC", "adj.P.Val"]
    ].to_csv(stats_file, index=False)

    print("\nFigure saved:", output_path)
    print("Gene statistics saved:", stats_file)


# ==========================================
# 11. GENERATE BOTH VOLCANO PLOTS
# ==========================================

make_annotated_volcano(
    "acquired_vs_naive.csv",
    "Acquired-resistant vs Naive – GSE86839",
    "GSE86839_acquired_annotated_volcano.png"
)

make_annotated_volcano(
    "residual_vs_naive.csv",
    "Residual vs Naive – GSE86839",
    "GSE86839_residual_annotated_volcano.png"
)

print("\n======================================")
print("BOTH ANNOTATED VOLCANO PLOTS COMPLETED")
print("======================================")
