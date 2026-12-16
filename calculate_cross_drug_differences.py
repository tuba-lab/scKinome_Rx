
from pathlib import Path
import pandas as pd

PROJECT_DIR = Path.cwd()
RESULTS_DIR = PROJECT_DIR / "results"

tax_file = RESULTS_DIR / "paclitaxel_candidate_comparison.csv"
pal_file = RESULTS_DIR / "palbociclib_candidate_expression.csv"

output_file = RESULTS_DIR / "cross_drug_candidate_differences.csv"

# Load previously calculated results
tax = pd.read_csv(tax_file)
pal = pd.read_csv(pal_file)

tax["gene"] = tax["gene"].astype(str).str.upper()
pal["gene"] = pal["gene"].astype(str).str.upper()

# Paclitaxel: resistant FCIBC02PR minus parental FCIBC02
tax = tax[["gene", "mean_difference"]].rename(
    columns={"mean_difference": "paclitaxel_resistant_minus_parental"}
)

# Exclude the seven suspicious cells.
# Compare the 693 Pal-treated cells with 1,061 controls.
pal_main = pal[pal["group"].isin(["control", "Pal"])].copy()

pal_wide = pal_main.pivot(
    index="gene",
    columns="group",
    values="mean_expression"
)

pal_wide["palbociclib_treated_minus_control"] = (
    pal_wide["Pal"] - pal_wide["control"]
)

pal_wide = pal_wide[
    ["control", "Pal", "palbociclib_treated_minus_control"]
].reset_index()

pal_wide = pal_wide.rename(columns={
    "control": "palbociclib_control_mean",
    "Pal": "palbociclib_treated_mean"
})

# Combine descriptive differences by gene
comparison = tax.merge(pal_wide, on="gene", how="outer")

comparison["same_direction"] = comparison.apply(
    lambda row: (
        "Yes"
        if pd.notna(row["paclitaxel_resistant_minus_parental"])
        and pd.notna(row["palbociclib_treated_minus_control"])
        and row["paclitaxel_resistant_minus_parental"] != 0
        and row["palbociclib_treated_minus_control"] != 0
        and (
            row["paclitaxel_resistant_minus_parental"] > 0
        ) == (
            row["palbociclib_treated_minus_control"] > 0
        )
        else "No or unavailable"
    ),
    axis=1
)

comparison.to_csv(output_file, index=False)

print("\nCross-drug descriptive comparison saved:")
print(output_file)

print("\nGenes with same-direction differences:")
print(
    comparison.loc[
        comparison["same_direction"] == "Yes",
        [
            "gene",
            "paclitaxel_resistant_minus_parental",
            "palbociclib_treated_minus_control"
        ]
    ].to_string(index=False)
)

print(
    "\nCAUTION: Paclitaxel compares parental and resistant populations; "
    "Palbociclib compares treatment and control. These are different "
    "biological contrasts, so same-direction differences are exploratory "
    "and do not prove conserved drug resistance."
)
