
import os
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

# ============================================================
# CROSS-DATASET KINASE VALIDATION
#
# GSE90564: Resistant vs Parental, individual cell lines
# GSE206242: Paclitaxel-resistant vs Parental, SUM159
# GSE86839: Acquired-resistant vs Naive, MDA-MB-231
#
# Positive log2FC = higher in resistant/acquired cells
# Negative log2FC = lower in resistant/acquired cells
# ============================================================

ROOT = os.getcwd()

OUTPUT_DIR = os.path.join(
    ROOT, "results", "cross_dataset_kinase_validation"
)
os.makedirs(OUTPUT_DIR, exist_ok=True)

GENES = ["CDK4", "CDK6", "DUSP1", "DUSP4", "FOS", "JUN"]

# ------------------------------------------------------------
# 1. Load GSE90564
# ------------------------------------------------------------

file_90564 = os.path.join(
    ROOT, "results", "GSE90564_six_gene_validation_results.csv"
)

df_90564 = pd.read_csv(file_90564)

required_90564 = [
    "Cell_Line", "Gene", "Log2_Mean_Difference",
    "P_Value", "Adjusted_P_Value"
]

if not all(c in df_90564.columns for c in required_90564):
    raise ValueError("Unexpected GSE90564 column names.")

gse90564 = df_90564[
    df_90564["Gene"].isin(GENES)
].copy()

gse90564 = gse90564.rename(columns={
    "Cell_Line": "Model",
    "Gene": "Gene_Symbol",
    "Log2_Mean_Difference": "log2FC",
    "P_Value": "P_Value",
    "Adjusted_P_Value": "FDR"
})

gse90564["Dataset"] = "GSE90564"
gse90564["Comparison"] = "Resistant_vs_Parental"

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
    raise ValueError("Unexpected GSE206242 column names.")

gse206242 = df_206242[
    df_206242["Gene"].isin(GENES)
].copy()

gse206242 = gse206242.rename(columns={
    "Gene": "Gene_Symbol",
    "log2FoldChange": "log2FC",
    "pvalue": "P_Value",
    "padj": "FDR"
})

gse206242["Dataset"] = "GSE206242"
gse206242["Model"] = "SUM159"
gse206242["Comparison"] = "Resistant_vs_Parental"

# ------------------------------------------------------------
# 3. Load GSE86839
# ------------------------------------------------------------

file_86839 = os.path.join(
    ROOT, "results", "GSE86839_gene_level_limma",
    "acquired_vs_naive_gene_level.csv"
)

df_86839 = pd.read_csv(file_86839)

required_86839 = [
    "Gene_Symbol", "logFC", "P.Value", "adj.P.Val"
]

if not all(c in df_86839.columns for c in required_86839):
    raise ValueError("Unexpected GSE86839 column names.")

gse86839 = df_86839[
    df_86839["Gene_Symbol"].isin(GENES)
].copy()

gse86839 = gse86839.rename(columns={
    "logFC": "log2FC",
    "P.Value": "P_Value",
    "adj.P.Val": "FDR"
})

gse86839["Dataset"] = "GSE86839"
gse86839["Model"] = "MDA-MB-231"
gse86839["Comparison"] = "Acquired_vs_Naive"

# ------------------------------------------------------------
# 4. Standardize and combine results
# ------------------------------------------------------------

columns = [
    "Dataset", "Model", "Comparison",
    "Gene_Symbol", "log2FC", "P_Value", "FDR"
]

all_results = pd.concat(
    [
        gse90564[columns],
        gse206242[columns],
        gse86839[columns]
    ],
    ignore_index=True
)

all_results["Direction"] = np.where(
    all_results["log2FC"] > 0,
    "Up",
    np.where(all_results["log2FC"] < 0, "Down", "No change")
)

all_results["Significant"] = (
    all_results["FDR"].notna() &
    (all_results["FDR"] < 0.05)
)

all_results.to_csv(
    os.path.join(OUTPUT_DIR, "all_kinase_results.csv"),
    index=False
)

# ------------------------------------------------------------
# 5. Summarize GSE90564 cell-line agreement
# ------------------------------------------------------------

summary_90564 = (
    gse90564.groupby("Gene_Symbol")
    .agg(
        Cell_Lines=("Model", "nunique"),
        Up=("log2FC", lambda x: (x > 0).sum()),
        Down=("log2FC", lambda x: (x < 0).sum()),
        Significant=("FDR", lambda x: (x < 0.05).sum()),
        Median_log2FC=("log2FC", "median"),
        Mean_log2FC=("log2FC", "mean")
    )
    .reset_index()
)

summary_90564.to_csv(
    os.path.join(OUTPUT_DIR, "GSE90564_cell_line_agreement.csv"),
    index=False
)

# ------------------------------------------------------------
# 6. Create dataset-level summary
# ------------------------------------------------------------

# GSE90564: median effect across cell lines.
# Other datasets: one model-level estimate each.

dataset_summary = (
    all_results.groupby(["Dataset", "Gene_Symbol"])
    .agg(
        Models=("Model", "nunique"),
        Median_log2FC=("log2FC", "median"),
        Mean_log2FC=("log2FC", "mean"),
        Significant_models=("Significant", "sum"),
        Positive_models=("log2FC", lambda x: (x > 0).sum()),
        Negative_models=("log2FC", lambda x: (x < 0).sum())
    )
    .reset_index()
)

dataset_summary["Overall_Direction"] = np.where(
    dataset_summary["Median_log2FC"] > 0,
    "Up",
    np.where(
        dataset_summary["Median_log2FC"] < 0,
        "Down",
        "No change"
    )
)

dataset_summary.to_csv(
    os.path.join(OUTPUT_DIR, "dataset_level_kinase_summary.csv"),
    index=False
)

# ------------------------------------------------------------
# 7. Compare direction across the three datasets
# ------------------------------------------------------------

direction_table = dataset_summary.pivot(
    index="Gene_Symbol",
    columns="Dataset",
    values="Overall_Direction"
).reindex(GENES)

direction_table.to_csv(
    os.path.join(OUTPUT_DIR, "kinase_direction_comparison.csv")
)

def consistency(row):
    directions = row.dropna().tolist()

    if len(directions) < 3:
        return "Incomplete dataset coverage"

    if len(set(directions)) == 1:
        return "Consistent direction across all datasets"

    if directions.count("Up") == 2 or directions.count("Down") == 2:
        return "Direction agreement in two of three datasets"

    return "Mixed directions"

direction_table["Interpretation"] = direction_table.apply(
    consistency, axis=1
)

direction_table.to_csv(
    os.path.join(OUTPUT_DIR, "kinase_direction_comparison.csv")
)

# ------------------------------------------------------------
# 8. Heatmap of dataset-level median log2FC
# ------------------------------------------------------------

heatmap_data = dataset_summary.pivot(
    index="Gene_Symbol",
    columns="Dataset",
    values="Median_log2FC"
).reindex(GENES)

heatmap_data = heatmap_data.reindex(
    columns=["GSE90564", "GSE206242", "GSE86839"]
)

plt.figure(figsize=(9, 6))

values = heatmap_data.to_numpy(dtype=float)

limit = np.nanmax(np.abs(values))
if not np.isfinite(limit) or limit == 0:
    limit = 1

image = plt.imshow(
    values,
    cmap="RdBu_r",
    aspect="auto",
    vmin=-limit,
    vmax=limit
)

plt.colorbar(image, label="Median log2 Fold Change")

plt.xticks(
    range(len(heatmap_data.columns)),
    heatmap_data.columns
)

plt.yticks(
    range(len(heatmap_data.index)),
    heatmap_data.index
)

plt.title("Six Kinase Candidates Across Three Datasets")
plt.xlabel("Dataset")
plt.ylabel("Kinase Gene")

for i in range(values.shape[0]):
    for j in range(values.shape[1]):
        if np.isfinite(values[i, j]):
            plt.text(
                j, i, f"{values[i, j]:.2f}",
                ha="center", va="center"
            )

plt.tight_layout()

plt.savefig(
    os.path.join(OUTPUT_DIR, "cross_dataset_kinase_heatmap.png"),
    dpi=300,
    bbox_inches="tight"
)

plt.close()

# ------------------------------------------------------------
# 9. Final report
# ------------------------------------------------------------

print("\n============================================")
print("CROSS-DATASET KINASE VALIDATION")
print("============================================")

print("\nAll individual results:")
print(
    all_results[
        ["Dataset", "Model", "Gene_Symbol",
         "log2FC", "FDR", "Direction", "Significant"]
    ].to_string(index=False)
)

print("\nGSE90564 cell-line agreement:")
print(summary_90564.to_string(index=False))

print("\nDataset-level direction comparison:")
print(direction_table.to_string())

print("\nResults saved in:")
print(OUTPUT_DIR)

print("\nAnalysis completed successfully.")
