
from pathlib import Path
import pandas as pd

# --------------------------------------------------
# 1. Define input files
# --------------------------------------------------

BASE = Path(__file__).resolve().parent

single_cell_file = BASE / "results" / "FCIBC02_kinase_expression_comparison.csv"

bulk_file = BASE / "results" / "GSE163361_FCIBC02_kinase_expression_comparison.csv"

chipseq_file = (
    BASE / "results" / "chipseq" /
    "pSTAT3_kinase_TSS_signal_comparison.csv"
)

output_dir = BASE / "results" / "integrated"
output_dir.mkdir(parents=True, exist_ok=True)

# --------------------------------------------------
# 2. Read the three result files
# --------------------------------------------------

print("Reading single-cell RNA-seq results...")
sc = pd.read_csv(single_cell_file)

print("Reading bulk RNA-seq results...")
bulk = pd.read_csv(bulk_file)

print("Reading pSTAT3 ChIP-seq results...")
chip = pd.read_csv(chipseq_file)

# --------------------------------------------------
# 3. Select relevant columns
# --------------------------------------------------

sc = sc[
    [
        "Gene",
        "Mean_difference_resistant_minus_parental",
        "Difference_expressing_cells_pct"
    ]
].copy()

sc = sc.rename(columns={
    "Gene": "gene",
    "Mean_difference_resistant_minus_parental":
        "single_cell_expression_difference",
    "Difference_expressing_cells_pct":
        "single_cell_expressing_cells_difference_pct"
})

bulk = bulk[
    [
        "Gene_ID",
        "parental_mean",
        "resistant_mean",
        "log2FC_pseudocount_0.01"
    ]
].copy()

bulk = bulk.rename(columns={
    "Gene_ID": "gene",
    "log2FC_pseudocount_0.01": "bulk_log2FC"
})

chip = chip[
    [
        "gene",
        "parental_mean_signal",
        "resistant_mean_signal",
        "difference_resistant_minus_parental"
    ]
].copy()

chip = chip.rename(columns={
    "difference_resistant_minus_parental":
        "pSTAT3_TSS_signal_difference"
})

# --------------------------------------------------
# 4. Merge using gene names
# --------------------------------------------------

print("\nIntegrating all three datasets...")

merged = sc.merge(bulk, on="gene", how="outer")
merged = merged.merge(chip, on="gene", how="outer")

# --------------------------------------------------
# 5. Assign direction of change
# --------------------------------------------------

def get_direction(value):
    if pd.isna(value):
        return "Not available"
    elif value > 0:
        return "Increased"
    elif value < 0:
        return "Decreased"
    else:
        return "Unchanged"


merged["single_cell_direction"] = (
    merged["single_cell_expression_difference"].apply(get_direction)
)

merged["bulk_direction"] = (
    merged["bulk_log2FC"].apply(get_direction)
)

merged["pSTAT3_direction"] = (
    merged["pSTAT3_TSS_signal_difference"].apply(get_direction)
)

# --------------------------------------------------
# 6. Compare directions
# --------------------------------------------------

direction_columns = [
    "single_cell_direction",
    "bulk_direction",
    "pSTAT3_direction"
]

def compare_directions(row):
    directions = [
        row[col] for col in direction_columns
        if row[col] in ["Increased", "Decreased"]
    ]

    if len(directions) == 3:
        if len(set(directions)) == 1:
            return "All three agree"
        elif directions.count("Increased") == 2:
            return "Two increased, one decreased"
        elif directions.count("Decreased") == 2:
            return "Two decreased, one increased"

    if len(directions) == 2:
        if len(set(directions)) == 1:
            return "Two available analyses agree"
        return "Two available analyses disagree"

    return "Insufficient evidence for comparison"


merged["direction_comparison"] = merged.apply(
    compare_directions, axis=1
)

# --------------------------------------------------
# 7. Arrange and save results
# --------------------------------------------------

merged = merged.sort_values("gene")

output_file = output_dir / "scKinome_integrated_results.csv"

merged.to_csv(output_file, index=False)

print("\nINTEGRATION COMPLETED")
print("----------------------")
print("Genes in integrated table:", len(merged))
print("Genes present in all three analyses:",
      merged[direction_columns].ne("Not available").all(axis=1).sum())

print("\nDirection comparison:")
print(merged[
    ["gene", "single_cell_direction",
     "bulk_direction", "pSTAT3_direction",
     "direction_comparison"]
].to_string(index=False))

print("\nSaved to:", output_file)
