
import scanpy as sc
import pandas as pd
import numpy as np
from scipy import sparse
from pathlib import Path

# 1. Load normalized dataset
adata = sc.read_h5ad("data/GSE163836_normalized.h5ad")

print("Dataset loaded successfully")
print("Total cells:", adata.n_obs)
print("Total genes:", adata.n_vars)

# 2. Select only the two comparable groups
groups = ["FCIBC02", "FCIBC02PR"]
subset = adata[adata.obs["group"].isin(groups)].copy()

parental = subset[subset.obs["group"] == "FCIBC02"]
resistant = subset[subset.obs["group"] == "FCIBC02PR"]

print("\nParental cells:", parental.n_obs)
print("Resistant cells:", resistant.n_obs)

# 3. Calculate mean expression and percentage expressed
def calculate_statistics(matrix):
    if sparse.issparse(matrix):
        mean_expression = np.asarray(matrix.mean(axis=0)).ravel()
        percent_expressed = (
            np.asarray((matrix > 0).mean(axis=0)).ravel() * 100
        )
    else:
        mean_expression = np.mean(matrix, axis=0)
        percent_expressed = np.mean(matrix > 0, axis=0) * 100

    return mean_expression, percent_expressed


parental_mean, parental_pct = calculate_statistics(parental.X)
resistant_mean, resistant_pct = calculate_statistics(resistant.X)

# 4. Create a results table
results = pd.DataFrame({
    "gene": subset.var_names,
    "parental_mean_expression": parental_mean,
    "resistant_mean_expression": resistant_mean,
    "expression_difference": resistant_mean - parental_mean,
    "parental_percent_expressing": parental_pct,
    "resistant_percent_expressing": resistant_pct,
    "difference_in_percent_expressing": resistant_pct - parental_pct
})

# 5. Filter genes detected in at least 10 cells overall
results = results[
    (results["parental_percent_expressing"] * parental.n_obs / 100
     + results["resistant_percent_expressing"] * resistant.n_obs / 100) >= 10
].copy()

# 6. Sort by expression difference
results = results.sort_values(
    "expression_difference",
    ascending=False
)

# 7. Save results
output_dir = Path("results/transcriptome_exploration")
output_dir.mkdir(parents=True, exist_ok=True)

output_file = output_dir / "transcriptome_expression_comparison.csv"
results.to_csv(output_file, index=False)

# 8. Display top results
print("\nTop 20 genes increased in resistant cells:")
print(results.head(20).to_string(index=False))

print("\nTop 20 genes decreased in resistant cells:")
print(results.tail(20).sort_values(
    "expression_difference"
).to_string(index=False))

print("\nGenes retained:", len(results))
print("Results saved to:", output_file)
