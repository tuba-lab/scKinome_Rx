
import os
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

# ============================================================
# GSE86839: Integrated mitochondrial ribosomal gene analysis
#
# Contrasts:
# 1. Acquired vs Naive
# 2. Residual vs Naive
# 3. Acquired vs Residual
#
# Positive logFC = higher in the first group.
# ============================================================

ROOT = os.getcwd()

BASE_DIR = os.path.join(
    ROOT, "results", "GSE86839_gene_level_limma"
)

DIRECT_DIR = os.path.join(
    ROOT, "results", "GSE86839_acquired_vs_residual"
)

OUTPUT_DIR = os.path.join(
    ROOT, "results", "GSE86839_integrated_analysis",
    "mitochondrial_analysis"
)

os.makedirs(OUTPUT_DIR, exist_ok=True)

FILES = {
    "Acquired_vs_Naive": os.path.join(
        BASE_DIR, "acquired_mitochondrial_gene_level.csv"
    ),
    "Residual_vs_Naive": os.path.join(
        BASE_DIR, "residual_mitochondrial_gene_level.csv"
    ),
    "Acquired_vs_Residual": os.path.join(
        DIRECT_DIR, "mitochondrial_direct_comparison.csv"
    )
}

# 1. Load the three mitochondrial result files
data = {}

for contrast, path in FILES.items():

    if not os.path.exists(path):
        raise FileNotFoundError(
            f"File not found: {path}"
        )

    df = pd.read_csv(path)

    required = ["Gene_Symbol", "logFC", "adj.P.Val"]

    missing = [
        col for col in required if col not in df.columns
    ]

    if missing:
        raise ValueError(
            f"{contrast} is missing columns: {missing}"
        )

    df = df[required].copy()
    df["Gene_Symbol"] = df["Gene_Symbol"].astype(str).str.strip()
    df = df.dropna(subset=required)
    df = df[df["Gene_Symbol"] != ""]

    if df["Gene_Symbol"].duplicated().any():
        raise ValueError(
            f"Duplicate genes found in {contrast}"
        )

    df = df.set_index("Gene_Symbol")
    data[contrast] = df

    print(f"{contrast}: {len(df)} genes loaded")

# 2. Merge all three contrasts
combined = pd.concat(
    [
        data["Acquired_vs_Naive"].rename(
            columns={
                "logFC": "Acquired_vs_Naive_logFC",
                "adj.P.Val": "Acquired_vs_Naive_FDR"
            }
        ),
        data["Residual_vs_Naive"].rename(
            columns={
                "logFC": "Residual_vs_Naive_logFC",
                "adj.P.Val": "Residual_vs_Naive_FDR"
            }
        ),
        data["Acquired_vs_Residual"].rename(
            columns={
                "logFC": "Acquired_vs_Residual_logFC",
                "adj.P.Val": "Acquired_vs_Residual_FDR"
            }
        )
    ],
    axis=1,
    join="inner"
)

combined.index.name = "Gene_Symbol"
combined = combined.reset_index()

# 3. Add direction and significance
contrasts = [
    "Acquired_vs_Naive",
    "Residual_vs_Naive",
    "Acquired_vs_Residual"
]

for contrast in contrasts:

    combined[f"{contrast}_Direction"] = np.where(
        combined[f"{contrast}_logFC"] > 0,
        "Up",
        np.where(
            combined[f"{contrast}_logFC"] < 0,
            "Down",
            "No change"
        )
    )

    combined[f"{contrast}_Significant"] = (
        combined[f"{contrast}_FDR"] < 0.05
    )

# 4. Classify mitochondrial expression patterns
def classify_pattern(row):

    a = row["Acquired_vs_Naive_logFC"]
    r = row["Residual_vs_Naive_logFC"]
    d = row["Acquired_vs_Residual_logFC"]

    a_sig = row["Acquired_vs_Naive_Significant"]
    r_sig = row["Residual_vs_Naive_Significant"]
    d_sig = row["Acquired_vs_Residual_Significant"]

    if a_sig and r_sig and np.sign(a) == np.sign(r):
        baseline = "Shared significant direction"
    elif a_sig and r_sig:
        baseline = "Opposite significant directions"
    elif a_sig:
        baseline = "Significant in acquired vs naive only"
    elif r_sig:
        baseline = "Significant in residual vs naive only"
    else:
        baseline = "Not significant in either baseline contrast"

    if d_sig and d > 0:
        direct = "Significantly higher in acquired"
    elif d_sig and d < 0:
        direct = "Significantly higher in residual"
    else:
        direct = "No significant direct difference"

    return pd.Series({
        "Baseline_Pattern": baseline,
        "Direct_Comparison": direct
    })

classifications = combined.apply(
    classify_pattern, axis=1
)

combined = pd.concat(
    [combined, classifications], axis=1
)

# 5. Save integrated table
combined.to_csv(
    os.path.join(
        OUTPUT_DIR,
        "GSE86839_mitochondrial_integrated_results.csv"
    ),
    index=False
)

# 6. Save gene lists by direct comparison
for group in combined["Direct_Comparison"].unique():

    filename = (
        group.lower()
        .replace(" ", "_")
        .replace("-", "_")
    )

    combined[
        combined["Direct_Comparison"] == group
    ].to_csv(
        os.path.join(OUTPUT_DIR, f"{filename}.csv"),
        index=False
    )

# 7. Summary
print("\n==========================================")
print("MITOCHONDRIAL INTEGRATED ANALYSIS")
print("==========================================")

print("Total mitochondrial genes:", len(combined))

print("\nBaseline patterns:")
print(
    combined["Baseline_Pattern"]
    .value_counts()
    .to_string()
)

print("\nDirect comparison:")
print(
    combined["Direct_Comparison"]
    .value_counts()
    .to_string()
)

# 8. Plot logFC values across all three comparisons
plot_data = combined.set_index("Gene_Symbol")[
    [
        "Acquired_vs_Naive_logFC",
        "Residual_vs_Naive_logFC",
        "Acquired_vs_Residual_logFC"
    ]
]

plt.figure(figsize=(10, 15))

plt.imshow(
    plot_data.values,
    aspect="auto",
    cmap="RdBu_r",
    interpolation="nearest"
)

plt.colorbar(label="log2 Fold Change")

plt.xticks(
    range(3),
    [
        "Acquired vs Naive",
        "Residual vs Naive",
        "Acquired vs Residual"
    ],
    rotation=25,
    ha="right"
)

plt.yticks(
    range(len(plot_data)),
    plot_data.index,
    fontsize=7
)

plt.title(
    "Mitochondrial Ribosomal Gene Expression Across GSE86839"
)

plt.tight_layout()

plt.savefig(
    os.path.join(
        OUTPUT_DIR,
        "GSE86839_mitochondrial_integrated_heatmap.png"
    ),
    dpi=300,
    bbox_inches="tight"
)

plt.close()

print("\nHeatmap generated.")
print("\nResults saved in:")
print(OUTPUT_DIR)

print("\nAnalysis completed successfully!")
