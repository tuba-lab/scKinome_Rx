import pandas as pd
from pathlib import Path

p = Path("results")

files = [
    "paclitaxel_candidate_comparison.csv",
    "paclitaxel_candidate_group_summary.csv",
    "paclitaxel_all_groups_summary.csv",
    "kinase_candidates_differential_expression.csv",
    "kinase_candidate_summary.csv",
    "palbociclib_candidate_expression.csv",
]

for name in files:
    path = p / name
    if path.exists():
        df = pd.read_csv(path)
        print(f"\n{'=' * 65}")
        print(name, "| Shape:", df.shape)
        print("Columns:", df.columns.tolist())
        print(df.head(5).to_string(index=False))
