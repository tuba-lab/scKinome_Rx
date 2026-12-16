
import pandas as pd
from pathlib import Path

# --------------------------------------------------
# 1. File paths
# --------------------------------------------------

BASE_DIR = Path(__file__).resolve().parents[2]

input_file = BASE_DIR / "results" / "GSE90564_six_gene_validation_results.csv"

gene_output = BASE_DIR / "results" / "GSE90564_six_gene_summary.csv"
cell_output = BASE_DIR / "results" / "GSE90564_cell_line_agreement_summary.csv"
tier_output = BASE_DIR / "results" / "GSE90564_tier_summary.csv"

# --------------------------------------------------
# 2. Load validation results
# --------------------------------------------------

df = pd.read_csv(input_file)

# Ensure correct data types
df["Direction_Agreement"] = (
    df["Direction_Agreement"].astype(str).str.lower().eq("true")
)

df["Significant_FDR"] = df["Adjusted_P_Value"] < 0.05

# --------------------------------------------------
# 3. Gene-wise summary
# --------------------------------------------------

gene_summary = (
    df.groupby(["Gene", "Tier", "Expected_Direction"])
    .agg(
        Cell_Lines_Tested=("Cell_Line", "nunique"),
        Direction_Agreement_Count=("Direction_Agreement", "sum"),
        Significant_Comparisons=("Significant_FDR", "sum"),
        Mean_Log2_Difference=("Log2_Mean_Difference", "mean")
    )
    .reset_index()
)

gene_summary["Direction_Agreement_Percent"] = (
    gene_summary["Direction_Agreement_Count"]
    / gene_summary["Cell_Lines_Tested"] * 100
)

gene_summary.to_csv(gene_output, index=False)

# --------------------------------------------------
# 4. Cell-line-wise summary
# --------------------------------------------------

cell_summary = (
    df.groupby("Cell_Line")
    .agg(
        Direction_Agreements=("Direction_Agreement", "sum"),
        Total_Genes=("Gene", "count"),
        Significant_Genes=("Significant_FDR", "sum")
    )
    .reset_index()
)

cell_summary["Agreement_Percent"] = (
    cell_summary["Direction_Agreements"]
    / cell_summary["Total_Genes"] * 100
)

cell_summary.to_csv(cell_output, index=False)

# --------------------------------------------------
# 5. Tier-wise summary
# --------------------------------------------------

tier_summary = (
    df.groupby("Tier")
    .agg(
        Total_Comparisons=("Gene", "count"),
        Direction_Agreements=("Direction_Agreement", "sum"),
        Significant_Comparisons=("Significant_FDR", "sum")
    )
    .reset_index()
)

tier_summary["Agreement_Percent"] = (
    tier_summary["Direction_Agreements"]
    / tier_summary["Total_Comparisons"] * 100
)

tier_summary.to_csv(tier_output, index=False)

# --------------------------------------------------
# 6. Print summaries
# --------------------------------------------------

print("\nGENE-WISE SUMMARY")
print(gene_summary.to_string(index=False))

print("\nCELL-LINE SUMMARY")
print(cell_summary.to_string(index=False))

print("\nTIER-WISE SUMMARY")
print(tier_summary.to_string(index=False))

print("\nSummary files successfully saved:")
print(gene_output)
print(cell_output)
print(tier_output)

