
import scanpy as sc
import pandas as pd
from pathlib import Path

input_file = "results/FCIBC02PR_vs_FCIBC02_all_genes.csv"
results = pd.read_csv(input_file)

# Identify mitochondrial genes by standard human gene-symbol prefix
results["is_mitochondrial"] = (
    results["names"].astype(str).str.upper().str.startswith("MT-")
)

print("Total ranked genes:", len(results))
print("Mitochondrial genes in ranking:",
      results["is_mitochondrial"].sum())

print("\nTop 20 before exclusion:")
print(results[["names", "logfoldchanges", "pvals_adj"]]
      .head(20).to_string(index=False))

# Exclude mitochondrial genes for an exploratory comparison
non_mito = results.loc[~results["is_mitochondrial"]].copy()

print("\nTop 20 after excluding mitochondrial genes:")
print(non_mito[["names", "logfoldchanges", "pvals_adj"]]
      .head(20).to_string(index=False))

Path("results").mkdir(exist_ok=True)
non_mito.to_csv(
    "results/FCIBC02PR_vs_FCIBC02_non_mito_ranked.csv",
    index=False
)

print("\nSaved: results/FCIBC02PR_vs_FCIBC02_non_mito_ranked.csv")
