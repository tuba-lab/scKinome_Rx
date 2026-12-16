from pathlib import Path
import numpy as np
import pandas as pd

# Run this script from the scKinome_Rx project folder.
input_path = Path("data/GSE163361_Cuff_Gene_Counts.csv.gz")
output_dir = Path("results")
output_dir.mkdir(exist_ok=True)

candidate_genes = [
    "CDK4", "CDK6", "CDK5", "CDK9", "CDK12", "ABL2", "AKT2", "AKT3",
    "MAPK13", "MAPK15", "PIK3C2A", "EGFR", "ERBB2", "MTOR", "BRAF",
    "RAF1", "JAK1", "JAK2", "SRC"
]

sample_columns = {
    "parental_1": "FC-IBC02_Parental_Vehicle_1",
    "parental_2": "FC-IBC02_Parental_Vehicle_2",
    "resistant_1": "FC-IBC02_Paclitaxel_resistant_Vehicle_1",
    "resistant_2": "FC-IBC02_Paclitaxel_resistant_Vehicle_2",
}

if not input_path.exists():
    raise FileNotFoundError(
        f"Cannot find {input_path}. Put the downloaded .csv.gz file inside the data folder."
    )

print("Reading GEO expression table...")
df = pd.read_csv(input_path, compression="gzip")

required_columns = ["Gene_ID", *sample_columns.values()]
missing_columns = [c for c in required_columns if c not in df.columns]
if missing_columns:
    raise ValueError(f"Missing expected columns: {missing_columns}")

if df["Gene_ID"].duplicated().any():
    raise ValueError("Duplicate Gene_ID values found. Resolve duplicates before summarising.")

indexed = df.set_index("Gene_ID")
missing_genes = [g for g in candidate_genes if g not in indexed.index]
if missing_genes:
    print("Candidate genes not found:", missing_genes)

available_genes = [g for g in candidate_genes if g in indexed.index]
result = indexed.loc[available_genes, list(sample_columns.values())].copy()
result.index.name = "Gene_ID"

parental_cols = [sample_columns["parental_1"], sample_columns["parental_2"]]
resistant_cols = [sample_columns["resistant_1"], sample_columns["resistant_2"]]

result["parental_mean"] = result[parental_cols].mean(axis=1)
result["resistant_mean"] = result[resistant_cols].mean(axis=1)
result["difference_resistant_minus_parental"] = (
    result["resistant_mean"] - result["parental_mean"]
)

# Descriptive log2 fold change; 0.01 is a small pseudocount.
result["log2FC_pseudocount_0.01"] = np.log2(
    (result["resistant_mean"] + 0.01) / (result["parental_mean"] + 0.01)
)

result = result.reset_index()
result.to_csv(output_dir / "GSE163361_FCIBC02_kinase_expression_comparison.csv", index=False)

print("\nAnalysis complete.")
print("Total genes in source file:", len(df))
print("Candidate genes found:", len(available_genes), "of", len(candidate_genes))
print("Output saved to:", output_dir / "GSE163361_FCIBC02_kinase_expression_comparison.csv")
print("\nResults sorted by log2 fold change:")
print(
    result.sort_values("log2FC_pseudocount_0.01", ascending=False)[
        ["Gene_ID", "parental_mean", "resistant_mean",
         "difference_resistant_minus_parental", "log2FC_pseudocount_0.01"]
    ].round(4).to_string(index=False)
)

print("\nInterpretation reminder:")
print("These are descriptive comparisons of two samples per group.")
print("Confirm biological replicate independence before inferential testing.")
print("Do not treat these RPKM-like processed values as raw read counts.")
