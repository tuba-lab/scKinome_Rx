
import pandas as pd
from pathlib import Path

ranking = pd.read_csv("results/paclitaxel_kinase_ranking.csv")
groups = pd.read_csv("results/paclitaxel_all_groups_summary.csv")

# Add the observed expression patterns for all three groups
wide = groups.pivot(
    index="gene",
    columns="group",
    values="mean_expression"
)

summary = ranking.merge(
    wide,
    left_on="names",
    right_index=True,
    how="left"
)

summary = summary.rename(columns={
    "names": "gene",
    "FCIBC02": "parental_mean",
    "FCIBC02PR": "FCIBC02PR_mean",
    "SUM149PR": "SUM149PR_mean"
})

# Explicitly flag that SUM149 has no parental comparator here
summary["SUM149_interpretation"] = (
    "Resistant derivative expression only; "
    "no SUM149 parental baseline available"
)

columns = [
    "gene", "rank", "logfoldchanges", "pvals_adj",
    "parental_mean", "FCIBC02PR_mean", "SUM149PR_mean",
    "SUM149_interpretation"
]

summary = summary[columns].sort_values("rank")

Path("results").mkdir(exist_ok=True)
summary.to_csv(
    "results/kinase_candidate_summary.csv",
    index=False
)

print(summary.to_string(index=False))
print("\nSaved: results/kinase_candidate_summary.csv")
