
import pandas as pd
from pathlib import Path

# --------------------------------------------------
# 1. PROJECT PATHS
# --------------------------------------------------

BASE = Path(__file__).resolve().parent.parent
INPUT = BASE / "results" / "cross_dataset_mitochondrial_validation"
CELL_FILE = INPUT / "GSE90564_mitochondrial_cell_line_results.csv"
LONG_FILE = INPUT / "mitochondrial_common_gene_results_long.csv"

OUTPUT = INPUT / "final_candidate_comparison"
OUTPUT.mkdir(parents=True, exist_ok=True)

# --------------------------------------------------
# 2. READ DATA
# --------------------------------------------------

long_df = pd.read_csv(LONG_FILE)
cell_df = pd.read_csv(CELL_FILE)

print("Dataset names found:")
print(long_df["Dataset"].unique())

# --------------------------------------------------
# 3. SELECT THE 19 CANDIDATE GENES
# --------------------------------------------------

genes = [
    "MRPL17", "MRPL18", "MRPL2", "MRPL27", "MRPL3",
    "MRPL36", "MRPL37", "MRPL40", "MRPL49", "MRPL51",
    "MRPL54", "MRPS10", "MRPS11", "MRPS18A", "MRPS21",
    "MRPS27", "MRPS34", "MRPS5", "MRPS9"
]

long_df["Gene_Symbol"] = long_df["Gene_Symbol"].astype(str).str.upper()
cell_df["Gene_Symbol"] = cell_df["Gene_Symbol"].astype(str).str.upper()

long_df = long_df[long_df["Gene_Symbol"].isin(genes)].copy()
cell_df = cell_df[cell_df["Gene_Symbol"].isin(genes)].copy()

# --------------------------------------------------
# 4. CLEAN NUMERIC COLUMNS
# --------------------------------------------------

for col in ["Effect", "FDR", "Significant_Models"]:
    if col in long_df.columns:
        long_df[col] = pd.to_numeric(long_df[col], errors="coerce")

for col in ["Effect", "P_Value", "FDR"]:
    if col in cell_df.columns:
        cell_df[col] = pd.to_numeric(cell_df[col], errors="coerce")

# --------------------------------------------------
# 5. CREATE THREE-DATASET COMPARISON
# --------------------------------------------------

effect_table = long_df.pivot(
    index="Gene_Symbol",
    columns="Dataset",
    values="Effect"
)

fdr_table = long_df.pivot(
    index="Gene_Symbol",
    columns="Dataset",
    values="FDR"
)

effect_table.columns = [
    f"{col}_Effect" for col in effect_table.columns
]

fdr_table.columns = [
    f"{col}_FDR" for col in fdr_table.columns
]

comparison = effect_table.join(fdr_table, how="outer")

# --------------------------------------------------
# 6. GSE90564 CELL-LINE CONSISTENCY
# --------------------------------------------------

cell_summary = (
    cell_df.groupby("Gene_Symbol")
    .agg(
        Number_of_Cell_Lines=("Cell_Line", "nunique"),
        Positive_Cell_Lines=("Effect", lambda x: (x > 0).sum()),
        Negative_Cell_Lines=("Effect", lambda x: (x < 0).sum()),
        Median_GSE90564_Effect=("Effect", "median"),
        Mean_GSE90564_Effect=("Effect", "mean"),
        Significant_Cell_Lines=("FDR", lambda x: (x < 0.05).sum())
    )
)

cell_summary["GSE90564_Consistency"] = (
    cell_summary["Positive_Cell_Lines"].astype(str)
    + "/"
    + cell_summary["Number_of_Cell_Lines"].astype(str)
    + " positive"
)

comparison = comparison.join(cell_summary, how="left")

# --------------------------------------------------
# 7. CHECK DIRECTIONAL AGREEMENT
# --------------------------------------------------

effect_columns = [
    col for col in comparison.columns
    if col.endswith("_Effect")
]

def direction(value):
    if pd.isna(value):
        return "Missing"
    if value > 0:
        return "Up"
    if value < 0:
        return "Down"
    return "No change"

for col in effect_columns:
    comparison[col.replace("_Effect", "_Direction")] = (
        comparison[col].apply(direction)
    )

direction_columns = [
    col for col in comparison.columns
    if col.endswith("_Direction")
]

def agreement(row):
    values = [
        row[col] for col in direction_columns
        if row[col] in ["Up", "Down"]
    ]

    if len(values) < 3:
        return "Incomplete"

    if all(x == "Up" for x in values):
        return "All Up"

    if all(x == "Down" for x in values):
        return "All Down"

    return "Mixed"

comparison["Three_Dataset_Agreement"] = comparison.apply(
    agreement, axis=1
)

# --------------------------------------------------
# 8. SIGNIFICANCE SUMMARY
# --------------------------------------------------

fdr_columns = [
    col for col in comparison.columns
    if col.endswith("_FDR")
]

def count_significant(row):
    return sum(
        pd.notna(row[col]) and row[col] < 0.05
        for col in fdr_columns
    )

comparison["Datasets_With_FDR_below_0.05"] = comparison.apply(
    count_significant, axis=1
)

# --------------------------------------------------
# 9. SAVE OUTPUTS
# --------------------------------------------------

comparison = comparison.reset_index()

comparison.to_csv(
    OUTPUT / "final_19_gene_comparison.csv",
    index=False
)

cell_df.to_csv(
    OUTPUT / "all_19_genes_cell_line_details.csv",
    index=False
)

# --------------------------------------------------
# 10. CREATE A SIMPLE CANDIDATE PRIORITY TABLE
# --------------------------------------------------

priority = comparison[
    [
        "Gene_Symbol",
        "Three_Dataset_Agreement",
        "Datasets_With_FDR_below_0.05",
        "Positive_Cell_Lines",
        "Negative_Cell_Lines",
        "Significant_Cell_Lines",
        "Median_GSE90564_Effect"
    ]
].copy()

priority = priority.sort_values(
    by=[
        "Datasets_With_FDR_below_0.05",
        "Significant_Cell_Lines"
    ],
    ascending=False
)

priority.to_csv(
    OUTPUT / "mitochondrial_candidate_priority_table.csv",
    index=False
)

# --------------------------------------------------
# 11. PRINT RESULTS
# --------------------------------------------------

print("\n" + "=" * 65)
print("FINAL MITOCHONDRIAL CANDIDATE COMPARISON")
print("=" * 65)

print("\nThree-dataset comparison:")
print(comparison.to_string(index=False))

print("\nCandidate priority table:")
print(priority.to_string(index=False))

print("\nDirectional agreement:")
print(comparison["Three_Dataset_Agreement"].value_counts())

print("\nOutput folder:")
print(OUTPUT)

print("\nAnalysis completed successfully.")
