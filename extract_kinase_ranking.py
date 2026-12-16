
import pandas as pd
from pathlib import Path

input_file = "results/FCIBC02PR_vs_FCIBC02_all_genes.csv"
results = pd.read_csv(input_file)

candidates = [
    "CDK4", "CDK6", "ABL2", "AKT2", "AKT3",
    "PIK3CA", "PIK3R3", "MTOR", "MAPK6",
    "MAPK7", "MAPK13", "MAPK15", "CDK9",
    "CDK12", "CDK16", "CDK18", "CDK19"
]

results["rank"] = range(1, len(results) + 1)

kinase_results = results[
    results["names"].astype(str).str.upper().isin(candidates)
].copy()

kinase_results = kinase_results.sort_values("rank")

print("Candidate kinase genes found:",
      kinase_results["names"].nunique(), "of", len(candidates))

print("\nCandidate-gene ranking:")
print(
    kinase_results[
        ["rank", "names", "logfoldchanges", "pvals_adj"]
    ].to_string(index=False)
)

Path("results").mkdir(exist_ok=True)
kinase_results.to_csv(
    "results/paclitaxel_kinase_ranking.csv",
    index=False
)

print("\nSaved: results/paclitaxel_kinase_ranking.csv")
