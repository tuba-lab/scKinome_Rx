import pandas as pd
from pathlib import Path

p = Path("results")

pac = pd.read_csv(p / "paclitaxel_all_groups_summary.csv")
pal = pd.read_csv(p / "palbociclib_candidate_expression.csv")

print("PACLitaxel summary groups:")
print(pac["group"].value_counts().to_string())

print("\nPalbociclib summary groups:")
print(pal["group"].value_counts().to_string())

print("\nPaclitaxel group means for selected genes:")
genes = ["CDK4", "CDK6", "ABL2", "AKT3", "MAPK15",
         "CDK12", "CDK9", "PIK3C2A"]

subset = pac[pac["gene"].isin(genes)]
print(
    subset.pivot(index="gene", columns="group", values="mean_expression")
    .to_string()
)

print("\nPalbociclib group means for the same genes:")
subset_pal = pal[
    (pal["gene"].isin(genes)) &
    (pal["group"].isin(["control", "Pal"]))
]
print(
    subset_pal.pivot(index="gene", columns="group",
                     values="mean_expression")
    .to_string()
)
