
import pandas as pd
import numpy as np
from pathlib import Path

input_file = "results/FCIBC02PR_vs_FCIBC02_all_genes.csv"
output_dir = Path("results/pathway_enrichment")
output_dir.mkdir(parents=True, exist_ok=True)

df = pd.read_csv(input_file)
df["names"] = df["names"].astype(str).str.strip()

# Remove mitochondrial genes and invalid values
df = df[
    ~df["names"].str.startswith("MT-")
    & np.isfinite(df["scores"])
    & np.isfinite(df["logfoldchanges"])
].copy()

# Remove duplicate gene symbols
df = (
    df.sort_values("scores", ascending=False)
      .drop_duplicates(subset="names")
)

# Save two alternative rankings
score_rank = df[["names", "scores"]].sort_values(
    "scores", ascending=False
)
lfc_rank = df[["names", "logfoldchanges"]].sort_values(
    "logfoldchanges", ascending=False
)

score_rank.to_csv(
    output_dir / "rank_by_score.rnk",
    sep="\t", header=False, index=False
)
lfc_rank.to_csv(
    output_dir / "rank_by_logfoldchange.rnk",
    sep="\t", header=False, index=False
)

print("Genes in each ranking:", len(df))
print("Score ranking saved.")
print("Log-fold-change ranking saved.")

# Compare ranking statistics
print("\nCorrelation between ranking statistics:")
print(df[["scores", "logfoldchanges"]].corr().to_string())

# Quantify ties
print("\nFraction of tied score values:")
print(df["scores"].duplicated(keep=False).mean())

print("\nFraction of tied log-fold changes:")
print(df["logfoldchanges"].duplicated(keep=False).mean())
