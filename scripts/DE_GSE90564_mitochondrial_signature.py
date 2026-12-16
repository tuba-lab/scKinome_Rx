
import pandas as pd
import numpy as np
from scipy.stats import ttest_ind
from pathlib import Path

# Input files
expression_file = Path(
    "results/GSE90564_gene_level_expression.csv"
)
metadata_file = Path(
    "results/GSE90564_sample_metadata_clean.csv"
)
signature_file = Path(
    "results/mitochondrial_translation/"
    "mitochondrial_ribosomal_gene_expression.csv"
)

# Output file
output_file = Path(
    "results/GSE90564_mitochondrial_gene_DE_results.csv"
)

# Load data
expression = pd.read_csv(expression_file)
metadata = pd.read_csv(metadata_file)
signature = pd.read_csv(signature_file)

# Clean metadata sample IDs
metadata["GEO_ID"] = (
    metadata["GEO_ID"].astype(str)
    .str.replace('"', '', regex=False)
)

# Select original 76-gene signature
signature_genes = (
    signature["gene"].astype(str).str.strip().tolist()
)

# Keep genes available in GSE90564
available = expression[
    expression["GeneName"].isin(signature_genes)
].copy()

sample_columns = [
    col for col in expression.columns
    if col != "GeneName"
]

# Verify sample matching
if set(sample_columns) != set(metadata["GEO_ID"]):
    raise ValueError("Expression and metadata sample IDs do not match.")

# Benjamini-Hochberg correction
def benjamini_hochberg(p_values):
    p = np.asarray(p_values, dtype=float)
    adjusted = np.full(len(p), np.nan)

    valid = np.isfinite(p)
    pv = p[valid]

    if len(pv) == 0:
        return adjusted

    order = np.argsort(pv)
    ranked = pv[order]
    n = len(ranked)

    corrected = ranked * n / np.arange(1, n + 1)
    corrected = np.minimum.accumulate(corrected[::-1])[::-1]
    corrected = np.clip(corrected, 0, 1)

    restored = np.empty(n)
    restored[order] = corrected
    adjusted[valid] = restored

    return adjusted

results = []

# Analyse each cell line separately
for cell_line in sorted(metadata["Cell_Line"].unique()):

    cell_meta = metadata[
        metadata["Cell_Line"] == cell_line
    ]

    parental_ids = cell_meta.loc[
        cell_meta["Group"] == "Parental", "GEO_ID"
    ].tolist()

    resistant_ids = cell_meta.loc[
        cell_meta["Group"] == "Resistant", "GEO_ID"
    ].tolist()

    cell_results = []

    for _, row in available.iterrows():

        gene = row["GeneName"]

        parental = row[parental_ids].astype(float).values
        resistant = row[resistant_ids].astype(float).values

        parental_mean = np.mean(parental)
        resistant_mean = np.mean(resistant)

        # Difference in mean log2 expression
        log2_fc = resistant_mean - parental_mean

        # Welch's independent two-sample t-test
        test = ttest_ind(
            resistant,
            parental,
            equal_var=False
        )

        cell_results.append({
            "Cell_Line": cell_line,
            "Gene": gene,
            "N_Parental": len(parental),
            "N_Resistant": len(resistant),
            "Parental_Mean": parental_mean,
            "Resistant_Mean": resistant_mean,
            "Log2_Fold_Change": log2_fc,
            "P_Value": test.pvalue
        })

    # Adjust p-values across the 75 genes
    p_values = [
        item["P_Value"] for item in cell_results
    ]

    adjusted = benjamini_hochberg(p_values)

    for item, fdr in zip(cell_results, adjusted):
        item["Adjusted_P_Value"] = fdr

        if item["Log2_Fold_Change"] > 0:
            item["Direction"] = "Upregulated"
        elif item["Log2_Fold_Change"] < 0:
            item["Direction"] = "Downregulated"
        else:
            item["Direction"] = "No change"

        results.append(item)

# Save results
result_df = pd.DataFrame(results)
result_df.to_csv(output_file, index=False)

print("Differential expression analysis completed.")
print("Total comparisons:", len(result_df))
print("Cell lines:", result_df["Cell_Line"].nunique())
print("Genes per cell line:",
      result_df.groupby("Cell_Line")["Gene"].count().to_dict())
print("Missing p-values:", result_df["P_Value"].isna().sum())
print("Significant at FDR < 0.05:",
      (result_df["Adjusted_P_Value"] < 0.05).sum())

print("\nResults by cell line:")
for cell_line, group in result_df.groupby("Cell_Line"):
    print(
        cell_line,
        "| Up:", (group["Log2_Fold_Change"] > 0).sum(),
        "| Down:", (group["Log2_Fold_Change"] < 0).sum(),
        "| FDR < 0.05:",
        (group["Adjusted_P_Value"] < 0.05).sum()
    )

print("\nSaved:", output_file)
