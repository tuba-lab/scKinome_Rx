
import os
import re
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

# ============================================================
# CROSS-DATASET MITOCHONDRIAL RIBOSOMAL GENE VALIDATION
#
# GSE90564: Five breast cancer cell lines
# GSE206242: SUM159 parental vs paclitaxel-resistant
# GSE86839: MDA-MB-231 acquired-resistant vs naive
#
# Positive effect = higher in resistant/acquired cells
# Negative effect = lower in resistant/acquired cells
# ============================================================

ROOT = os.getcwd()

OUTPUT_DIR = os.path.join(
    ROOT, "results", "cross_dataset_mitochondrial_validation"
)
os.makedirs(OUTPUT_DIR, exist_ok=True)

PATTERN = r"^MRPL[0-9]+[A-Z]?$|^MRPS[0-9]+[A-Z]?$"

# ------------------------------------------------------------
# 1. Load GSE90564
# ------------------------------------------------------------

file_90564 = os.path.join(
    ROOT, "results", "GSE90564_mitochondrial_gene_DE_results.csv"
)

df_90564 = pd.read_csv(file_90564)

required_90564 = [
    "Cell_Line", "Gene", "Log2_Fold_Change",
    "P_Value", "Adjusted_P_Value"
]

if not all(c in df_90564.columns for c in required_90564):
    raise ValueError("Unexpected GSE90564 columns.")

gse90564 = df_90564[
    df_90564["Gene"].astype(str).str.match(PATTERN)
].copy()

gse90564 = gse90564.rename(columns={
    "Gene": "Gene_Symbol",
    "Log2_Fold_Change": "Effect",
    "P_Value": "P_Value",
    "Adjusted_P_Value": "FDR"
})

gse90564["Dataset"] = "GSE90564"

# ------------------------------------------------------------
# 2. Load GSE206242
# ------------------------------------------------------------

file_206242 = os.path.join(
    ROOT, "results", "GSE206242_DESeq2",
    "GSE206242_DESeq2_all_genes.csv"
)

df_206242 = pd.read_csv(file_206242)

required_206242 = [
    "Gene", "log2FoldChange", "pvalue", "padj"
]

if not all(c in df_206242.columns for c in required_206242):
    raise ValueError("Unexpected GSE206242 columns.")

gse206242 = df_206242[
    df_206242["Gene"].astype(str).str.match(PATTERN)
].copy()

gse206242 = gse206242.rename(columns={
    "Gene": "Gene_Symbol",
    "log2FoldChange": "Effect",
    "pvalue": "P_Value",
    "padj": "FDR"
})

gse206242["Dataset"] = "GSE206242"
gse206242["Model"] = "SUM159"

# ------------------------------------------------------------
# 3. Load GSE86839
# ------------------------------------------------------------

file_86839 = os.path.join(
    ROOT, "results", "GSE86839_gene_level_limma",
    "acquired_mitochondrial_gene_level.csv"
)

df_86839 = pd.read_csv(file_86839)

required_86839 = [
    "Gene_Symbol", "logFC", "P.Value", "adj.P.Val"
]

if not all(c in df_86839.columns for c in required_86839):
    raise ValueError("Unexpected GSE86839 columns.")

gse86839 = df_86839[
    df_86839["Gene_Symbol"].astype(str).str.match(PATTERN)
].copy()

gse86839 = gse86839.rename(columns={
    "logFC": "Effect",
    "P.Value": "P_Value",
    "adj.P.Val": "FDR"
})

gse86839["Dataset"] = "GSE86839"
gse86839["Model"] = "MDA-MB-231"

# ------------------------------------------------------------
# 4. Standardize gene names and numeric columns
# ------------------------------------------------------------

for df in [gse90564, gse206242, gse86839]:

    df["Gene_Symbol"] = (
        df["Gene_Symbol"].astype(str).str.strip()
    )

    for col in ["Effect", "P_Value", "FDR"]:
        df[col] = pd.to_numeric(df[col], errors="coerce")

    df.dropna(subset=["Gene_Symbol", "Effect"], inplace=True)

# Save individual cell-line results
gse90564.to_csv(
    os.path.join(OUTPUT_DIR, "GSE90564_mitochondrial_cell_line_results.csv"),
    index=False
)

# ------------------------------------------------------------
# 5. Calculate GSE90564 cell-line summary
# ------------------------------------------------------------

summary_90564 = (
    gse90564.groupby("Gene_Symbol")
    .agg(
        Cell_Lines=("Cell_Line", "nunique"),
        Positive_Cell_Lines=("Effect", lambda x: (x > 0).sum()),
        Negative_Cell_Lines=("Effect", lambda x: (x < 0).sum()),
        Significant_Cell_Lines=("FDR", lambda x: (x < 0.05).sum()),
        Median_Effect=("Effect", "median"),
        Mean_Effect=("Effect", "mean")
    )
    .reset_index()
)

summary_90564.to_csv(
    os.path.join(OUTPUT_DIR, "GSE90564_mitochondrial_summary.csv"),
    index=False
)

# ------------------------------------------------------------
# 6. Create dataset-level estimates
# ------------------------------------------------------------

summary_90564["Dataset"] = "GSE90564"

summary_90564 = summary_90564.rename(columns={
    "Median_Effect": "Effect",
    "Significant_Cell_Lines": "Significant_Models"
})

summary_90564["FDR"] = np.nan
summary_90564["P_Value"] = np.nan

summary_206242 = gse206242[
    ["Gene_Symbol", "Effect", "P_Value", "FDR", "Dataset"]
].copy()

summary_206242["Significant_Models"] = (
    summary_206242["FDR"] < 0.05
).astype(int)

summary_86839 = gse86839[
    ["Gene_Symbol", "Effect", "P_Value", "FDR", "Dataset"]
].copy()

summary_86839["Significant_Models"] = (
    summary_86839["FDR"] < 0.05
).astype(int)

dataset_results = pd.concat(
    [
        summary_90564[
            ["Gene_Symbol", "Dataset", "Effect", "FDR",
             "Significant_Models"]
        ],
        summary_206242[
            ["Gene_Symbol", "Dataset", "Effect", "FDR",
             "Significant_Models"]
        ],
        summary_86839[
            ["Gene_Symbol", "Dataset", "Effect", "FDR",
             "Significant_Models"]
        ]
    ],
    ignore_index=True
)

# ------------------------------------------------------------
# 7. Restrict to genes present in all three datasets
# ------------------------------------------------------------

gene_sets = [
    set(gse90564["Gene_Symbol"]),
    set(gse206242["Gene_Symbol"]),
    set(gse86839["Gene_Symbol"])
]

common_genes = sorted(set.intersection(*gene_sets))

print("\n==========================================")
print("DATASET COVERAGE")
print("==========================================")

print("GSE90564 unique genes:", len(gene_sets[0]))
print("GSE206242 unique genes:", len(gene_sets[1]))
print("GSE86839 unique genes:", len(gene_sets[2]))
print("Genes common to all three:", len(common_genes))

if len(common_genes) == 0:
    raise ValueError("No common mitochondrial genes found.")

common_results = dataset_results[
    dataset_results["Gene_Symbol"].isin(common_genes)
].copy()

# ------------------------------------------------------------
# 8. Build comparison matrix
# ------------------------------------------------------------

effect_matrix = common_results.pivot(
    index="Gene_Symbol",
    columns="Dataset",
    values="Effect"
)

effect_matrix = effect_matrix.reindex(
    columns=["GSE90564", "GSE206242", "GSE86839"]
)

effect_matrix.to_csv(
    os.path.join(
        OUTPUT_DIR,
        "mitochondrial_cross_dataset_effect_matrix.csv"
    )
)

# ------------------------------------------------------------
# 9. Classify directional agreement
# ------------------------------------------------------------

def classify_direction(row):

    directions = [
        "Up" if x > 0 else "Down" if x < 0 else "No change"
        for x in row.dropna()
    ]

    if len(directions) != 3:
        return "Incomplete coverage"

    if len(set(directions)) == 1:
        return "Consistent direction across all datasets"

    if directions.count("Up") == 2:
        return "Up in two of three datasets"

    if directions.count("Down") == 2:
        return "Down in two of three datasets"

    return "Mixed directions"


comparison = effect_matrix.copy()

comparison["Direction_Pattern"] = comparison.apply(
    classify_direction, axis=1
)

comparison.to_csv(
    os.path.join(
        OUTPUT_DIR,
        "mitochondrial_directional_agreement.csv"
    )
)

# ------------------------------------------------------------
# 10. Save common gene-level detailed table
# ------------------------------------------------------------

common_results.to_csv(
    os.path.join(
        OUTPUT_DIR,
        "mitochondrial_common_gene_results_long.csv"
    ),
    index=False
)

# ------------------------------------------------------------
# 11. Create heatmap
# ------------------------------------------------------------

plot_data = effect_matrix.dropna(axis=0, how="any")

if not plot_data.empty:

    values = plot_data.to_numpy(dtype=float)

    limit = np.nanmax(np.abs(values))
    if not np.isfinite(limit) or limit == 0:
        limit = 1

    plt.figure(figsize=(9, max(8, len(plot_data) * 0.18)))

    image = plt.imshow(
        values,
        aspect="auto",
        cmap="RdBu_r",
        vmin=-limit,
        vmax=limit,
        interpolation="nearest"
    )

    plt.colorbar(
        image,
        label="log2 Fold Change / Effect Estimate"
    )

    plt.xticks(
        range(3),
        ["GSE90564", "GSE206242", "GSE86839"]
    )

    plt.yticks(
        range(len(plot_data)),
        plot_data.index,
        fontsize=7
    )

    plt.xlabel("Dataset")
    plt.ylabel("Mitochondrial Ribosomal Gene")

    plt.title(
        "Cross-Dataset Mitochondrial Ribosomal Expression"
    )

    plt.tight_layout()

    plt.savefig(
        os.path.join(
            OUTPUT_DIR,
            "cross_dataset_mitochondrial_heatmap.png"
        ),
        dpi=300,
        bbox_inches="tight"
    )

    plt.close()

# ------------------------------------------------------------
# 12. Final summary
# ------------------------------------------------------------

print("\n==========================================")
print("CROSS-DATASET MITOCHONDRIAL VALIDATION")
print("==========================================")

print("\nDirectional agreement:")
print(
    comparison["Direction_Pattern"]
    .value_counts()
    .to_string()
)

print("\nGenes with consistent direction:")
print(
    comparison[
        comparison["Direction_Pattern"] ==
        "Consistent direction across all datasets"
    ].index.tolist()
)

print("\nGSE90564 cell-line summary:")
print(
    summary_90564[
        [
            "Gene_Symbol",
            "Cell_Lines",
            "Positive_Cell_Lines",
            "Negative_Cell_Lines",
            "Significant_Models"
        ]
    ].head(15).to_string(index=False)
)

print("\nResults saved in:")
print(OUTPUT_DIR)

print("\nAnalysis completed successfully.")
