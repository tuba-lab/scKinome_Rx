
import os
import pandas as pd
import numpy as np

# ============================================================
# GSE86839: Integrated comparison of three contrasts
#
# 1. Acquired vs Naive
# 2. Residual vs Naive
# 3. Acquired vs Residual
#
# Positive logFC means higher expression in the first group.
# ============================================================

ROOT = os.getcwd()

INPUT_DIRS = {
    "acquired_vs_naive": os.path.join(
        ROOT, "results", "GSE86839_gene_level_limma"
    ),
    "acquired_vs_residual": os.path.join(
        ROOT, "results", "GSE86839_acquired_vs_residual"
    )
}

OUTPUT_DIR = os.path.join(
    ROOT, "results", "GSE86839_integrated_analysis"
)

os.makedirs(OUTPUT_DIR, exist_ok=True)

FILES = {
    "acquired_vs_naive": os.path.join(
        INPUT_DIRS["acquired_vs_naive"],
        "acquired_vs_naive_gene_level.csv"
    ),
    "residual_vs_naive": os.path.join(
        INPUT_DIRS["acquired_vs_naive"],
        "residual_vs_naive_gene_level.csv"
    ),
    "acquired_vs_residual": os.path.join(
        INPUT_DIRS["acquired_vs_residual"],
        "Acquired_vs_Residual_all_genes.csv"
    )
}

# 1. Load and validate files
data = {}

for contrast, path in FILES.items():
    if not os.path.exists(path):
        raise FileNotFoundError(
            f"File not found for {contrast}:\n{path}"
        )

    df = pd.read_csv(path)

    required = ["Gene_Symbol", "logFC", "adj.P.Val"]

    missing = [col for col in required if col not in df.columns]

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
            f"Duplicate gene symbols found in {contrast}. "
            "Resolve duplicates before integrating."
        )

    df = df.set_index("Gene_Symbol")
    data[contrast] = df

    print(
        f"{contrast}: {len(df)} genes loaded"
    )

# 2. Combine all contrasts
combined = pd.concat(
    [
        data["acquired_vs_naive"].rename(
            columns={
                "logFC": "Acquired_vs_Naive_logFC",
                "adj.P.Val": "Acquired_vs_Naive_FDR"
            }
        ),
        data["residual_vs_naive"].rename(
            columns={
                "logFC": "Residual_vs_Naive_logFC",
                "adj.P.Val": "Residual_vs_Naive_FDR"
            }
        ),
        data["acquired_vs_residual"].rename(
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

# 3. Define significance and direction
contrasts = [
    "Acquired_vs_Naive",
    "Residual_vs_Naive",
    "Acquired_vs_Residual"
]

for contrast in contrasts:
    combined[f"{contrast}_Significant"] = (
        combined[f"{contrast}_FDR"] < 0.05
    )

    combined[f"{contrast}_Direction"] = np.where(
        combined[f"{contrast}_logFC"] > 0,
        "Up",
        np.where(
            combined[f"{contrast}_logFC"] < 0,
            "Down",
            "No change"
        )
    )

# 4. Classify expression patterns
def classify(row):
    a_sig = row["Acquired_vs_Naive_Significant"]
    r_sig = row["Residual_vs_Naive_Significant"]

    a_dir = row["Acquired_vs_Naive_Direction"]
    r_dir = row["Residual_vs_Naive_Direction"]

    if a_sig and r_sig:
        if a_dir == r_dir:
            return "Shared same-direction change"
        return "Opposite-direction change"

    if a_sig:
        return "Acquired-specific vs naive"

    if r_sig:
        return "Residual-specific vs naive"

    return "Not significant in either baseline contrast"


combined["Baseline_Comparison_Pattern"] = combined.apply(
    classify, axis=1
)

# 5. Save integrated table
combined.to_csv(
    os.path.join(
        OUTPUT_DIR,
        "GSE86839_integrated_three_contrasts.csv"
    ),
    index=False
)

# 6. Save pattern-specific gene lists
for pattern in combined["Baseline_Comparison_Pattern"].unique():
    safe_name = (
        pattern.lower()
        .replace(" ", "_")
        .replace("-", "_")
    )

    subset = combined[
        combined["Baseline_Comparison_Pattern"] == pattern
    ]

    subset.to_csv(
        os.path.join(
            OUTPUT_DIR,
            f"{safe_name}.csv"
        ),
        index=False
    )

# 7. Six kinase candidates
kinases = ["CDK4", "CDK6", "DUSP1", "DUSP4", "FOS", "JUN"]

kinase_results = combined[
    combined["Gene_Symbol"].isin(kinases)
].copy()

kinase_results.to_csv(
    os.path.join(
        OUTPUT_DIR,
        "six_kinase_integrated_results.csv"
    ),
    index=False
)

# 8. Mitochondrial ribosomal genes
mito_mask = combined["Gene_Symbol"].str.match(
    r"^MRPL[0-9]+[A-Z]?$|^MRPS[0-9]+[A-Z]?$"
)

mito_results = combined[mito_mask].copy()

mito_results.to_csv(
    os.path.join(
        OUTPUT_DIR,
        "mitochondrial_integrated_results.csv"
    ),
    index=False
)

# 9. Summary
print("\n========================================")
print("INTEGRATED GSE86839 ANALYSIS")
print("========================================")

print("Genes present in all three contrasts:", len(combined))

print("\nBaseline comparison patterns:")
print(
    combined["Baseline_Comparison_Pattern"]
    .value_counts()
    .to_string()
)

print("\nSix kinase candidates:")
print(
    kinase_results[
        [
            "Gene_Symbol",
            "Acquired_vs_Naive_logFC",
            "Acquired_vs_Naive_FDR",
            "Residual_vs_Naive_logFC",
            "Residual_vs_Naive_FDR",
            "Acquired_vs_Residual_logFC",
            "Acquired_vs_Residual_FDR"
        ]
    ].to_string(index=False)
)

print("\nMitochondrial ribosomal genes:", len(mito_results))

print("\nResults saved to:")
print(OUTPUT_DIR)

print("\nAnalysis completed.")
