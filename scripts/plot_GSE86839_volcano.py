
import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path

# Input and output paths
base = Path("results/GSE86839_limma")
output = base / "volcano_plots"
output.mkdir(exist_ok=True)

# Read differential expression results
acquired = pd.read_csv(base / "acquired_vs_naive.csv")
residual = pd.read_csv(base / "residual_vs_naive.csv")

# Plotting function
def make_volcano(data, title, filename):

    # Check required columns
    print("\nColumns:", data.columns.tolist())

    # Use common limma column names
    logfc_col = "logFC"
    p_col = "adj.P.Val"

    if logfc_col not in data.columns or p_col not in data.columns:
        raise ValueError(
            "Expected logFC and adj.P.Val columns. "
            "Please check the CSV column names."
        )

    df = data.copy()
    df[logfc_col] = pd.to_numeric(df[logfc_col], errors="coerce")
    df[p_col] = pd.to_numeric(df[p_col], errors="coerce")
    df = df.dropna(subset=[logfc_col, p_col])

    # Avoid log10(0)
    df["neg_log10_FDR"] = -df[p_col].clip(lower=1e-300).apply(
        lambda x: __import__("math").log10(x)
    )

    significant = df[p_col] < 0.05

    plt.figure(figsize=(10, 7))

    plt.scatter(
        df.loc[~significant, logfc_col],
        df.loc[~significant, "neg_log10_FDR"],
        alpha=0.5,
        s=12,
        label="Not significant"
    )

    plt.scatter(
        df.loc[significant, logfc_col],
        df.loc[significant, "neg_log10_FDR"],
        alpha=0.7,
        s=15,
        label="FDR < 0.05"
    )

    plt.axhline(-__import__("math").log10(0.05), linestyle="--")
    plt.axvline(0, linestyle="-", linewidth=0.8)

    plt.title(title)
    plt.xlabel("log2 Fold Change")
    plt.ylabel("-log10 Adjusted P-value")
    plt.legend()
    plt.tight_layout()

    plt.savefig(output / filename, dpi=300, bbox_inches="tight")
    plt.close()

    print("Saved:", output / filename)
    print("Significant probes:", significant.sum())

# Generate both plots
make_volcano(
    acquired,
    "Acquired-resistant vs Naive – GSE86839",
    "GSE86839_acquired_vs_naive_volcano.png"
)

make_volcano(
    residual,
    "Residual vs Naive – GSE86839",
    "GSE86839_residual_vs_naive_volcano.png"
)

print("\nBoth volcano plots generated successfully!")
