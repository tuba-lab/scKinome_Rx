
import pandas as pd
import numpy as np
from scipy.stats import ttest_ind
from pathlib import Path
from statsmodels.stats.multitest import multipletests

# --------------------------------------------------
# 1. Define project paths
# --------------------------------------------------

BASE_DIR = Path(__file__).resolve().parents[2]

expression_file = BASE_DIR / "results" / "GSE90564_gene_level_expression.csv"
metadata_file = BASE_DIR / "results" / "GSE90564_sample_metadata_clean.csv"

output_file = BASE_DIR / "results" / "GSE90564_six_gene_validation_results.csv"

# --------------------------------------------------
# 2. Define the frozen six-gene signature
# --------------------------------------------------

expected_directions = {
    "CDK4": "Down",
    "DUSP4": "Up",
    "JUN": "Down",
    "CDK6": "Up",
    "DUSP1": "Up",
    "FOS": "Up"
}

tiers = {
    "CDK4": 1,
    "DUSP4": 1,
    "JUN": 1,
    "CDK6": 2,
    "DUSP1": 2,
    "FOS": 2
}

# --------------------------------------------------
# 3. Load expression data and metadata
# --------------------------------------------------

print("Loading expression data and metadata...")

expression = pd.read_csv(expression_file)
metadata = pd.read_csv(metadata_file)

expression["GeneName"] = expression["GeneName"].astype(str).str.strip()
metadata["GEO_ID"] = metadata["GEO_ID"].astype(str).str.strip().str.strip('"')

# --------------------------------------------------
# 4. Select the six candidate genes
# --------------------------------------------------

genes = list(expected_directions.keys())

expression = expression[expression["GeneName"].isin(genes)].copy()

if expression["GeneName"].duplicated().any():
    raise ValueError("Duplicate GeneName entries found in expression matrix.")

expression = expression.set_index("GeneName")

# --------------------------------------------------
# 5. Verify sample matching
# --------------------------------------------------

sample_columns = [column for column in expression.columns
                  if column in metadata["GEO_ID"].tolist()]

if len(sample_columns) != len(metadata):
    raise ValueError(
        f"Sample mismatch: {len(sample_columns)} expression samples "
        f"matched against {len(metadata)} metadata samples."
    )

expression = expression[sample_columns]

print(f"Matched samples: {len(sample_columns)}")
print(f"Candidate genes found: {len(expression)}")

# --------------------------------------------------
# 6. Differential expression within each cell line
# --------------------------------------------------

results = []

for cell_line in sorted(metadata["Cell_Line"].unique()):

    line_metadata = metadata[metadata["Cell_Line"] == cell_line]

    parental_samples = line_metadata.loc[
        line_metadata["Group"] == "Parental", "GEO_ID"
    ].tolist()

    resistant_samples = line_metadata.loc[
        line_metadata["Group"] == "Resistant", "GEO_ID"
    ].tolist()

    for gene in genes:

        parental_values = expression.loc[gene, parental_samples].astype(float)
        resistant_values = expression.loc[gene, resistant_samples].astype(float)

        parental_mean = parental_values.mean()
        resistant_mean = resistant_values.mean()

        # Expression is already log2-transformed.
        # Therefore, this difference is the log2 mean difference.
        log2_mean_difference = resistant_mean - parental_mean

        test = ttest_ind(
            resistant_values,
            parental_values,
            equal_var=False
        )

        if log2_mean_difference > 0:
            observed_direction = "Up"
        elif log2_mean_difference < 0:
            observed_direction = "Down"
        else:
            observed_direction = "No change"

        expected_direction = expected_directions[gene]

        direction_agreement = (
            observed_direction == expected_direction
        )

        results.append({
            "Cell_Line": cell_line,
            "Gene": gene,
            "Tier": tiers[gene],
            "Expected_Direction": expected_direction,
            "Observed_Direction": observed_direction,
            "Direction_Agreement": direction_agreement,
            "Parental_Mean": parental_mean,
            "Resistant_Mean": resistant_mean,
            "Log2_Mean_Difference": log2_mean_difference,
            "P_Value": test.pvalue,
            "Parental_n": len(parental_values),
            "Resistant_n": len(resistant_values)
        })

# --------------------------------------------------
# 7. Multiple-testing correction
# --------------------------------------------------

results_df = pd.DataFrame(results)

results_df["Adjusted_P_Value"] = np.nan

for cell_line in results_df["Cell_Line"].unique():

    mask = results_df["Cell_Line"] == cell_line

    adjusted = multipletests(
        results_df.loc[mask, "P_Value"],
        method="fdr_bh"
    )[1]

    results_df.loc[mask, "Adjusted_P_Value"] = adjusted

# --------------------------------------------------
# 8. Save results
# --------------------------------------------------

results_df.to_csv(output_file, index=False)

print("\nSix-gene validation completed.")
print(f"Total comparisons: {len(results_df)}")
print(f"Results saved to: {output_file}")

print("\nDirection agreement by cell line:")
print(
    results_df.groupby("Cell_Line")["Direction_Agreement"]
    .agg(["sum", "count"])
)

print("\nFull results:")
print(
    results_df[
        [
            "Cell_Line",
            "Gene",
            "Expected_Direction",
            "Observed_Direction",
            "Direction_Agreement",
            "Log2_Mean_Difference",
            "P_Value",
            "Adjusted_P_Value"
        ]
    ].to_string(index=False)
)
