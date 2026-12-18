
from pathlib import Path
import pandas as pd

ROOT = Path.cwd()
RESULTS = ROOT / "results"

ml = pd.read_csv(
    RESULTS / "FCIBC02_combined_gene_ranking.csv"
)

de = pd.read_csv(
    RESULTS / "FCIBC02_differential_expression.csv"
)

# Keep the top 500 ML-ranked genes
ml_top = ml.head(500).copy()

# Merge by gene symbol
combined = ml_top.merge(
    de,
    left_on="Gene",
    right_on="Gene",
    how="inner"
)

combined = combined.sort_values(
    "Importance",
    ascending=False
)

combined.to_csv(
    RESULTS / "FCIBC02_ML_DE_intersection.csv",
    index=False
)

# Display selected genes of particular interest
candidate_names = [
    "CDK4", "CDK6", "LYN", "PRKDC",
    "EGFR", "WEE1", "PLK2", "MAPKAP1",
    "CDK7", "AURKB", "RAF1", "AKT2"
]

candidates = combined[
    combined["Gene"].isin(candidate_names)
].copy()

candidates.to_csv(
    RESULTS / "FCIBC02_priority_kinase_candidates.csv",
    index=False
)

print("ML-DE overlapping genes:", len(combined))

print("\nPRIORITY CANDIDATES:")
print(
    candidates[
        ["Gene", "Importance", "Log2FC", "P_value", "FDR"]
    ].to_string(index=False)
)

print("\nSaved integrated results.")
