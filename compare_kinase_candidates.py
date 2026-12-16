import pandas as pd
from pathlib import Path

results = Path("results")

de = pd.read_csv(results / "FCIBC02PR_vs_FCIBC02_all_genes.csv")
candidates = pd.read_csv(results / "candidate_kinase_genes.csv")

de["names"] = de["names"].astype(str).str.upper()
candidates["gene"] = candidates["gene"].astype(str).str.upper()

merged = candidates.merge(
    de,
    left_on="gene",
    right_on="names",
    how="left"
)

merged = merged[
    ["gene", "scores", "logfoldchanges", "pvals", "pvals_adj"]
].sort_values("logfoldchanges", ascending=False, na_position="last")

out = results / "kinase_candidates_differential_expression.csv"
merged.to_csv(out, index=False)

print(f"Saved: {out}")
print(merged.to_string(index=False))
