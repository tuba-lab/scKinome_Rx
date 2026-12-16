
import scanpy as sc
import pandas as pd
import numpy as np
from scipy import sparse
from pathlib import Path

# 1. Load normalized dataset
adata = sc.read_h5ad("data/GSE163836_normalized.h5ad")

# 2. Select parental and resistant groups
adata = adata[
    adata.obs["group"].isin(["FCIBC02", "FCIBC02PR"])
].copy()

parental = adata[adata.obs["group"] == "FCIBC02"]
resistant = adata[adata.obs["group"] == "FCIBC02PR"]

print("Parental cells:", parental.n_obs)
print("Resistant cells:", resistant.n_obs)

# 3. Calculate gene expression statistics
def calculate_stats(matrix):
    if sparse.issparse(matrix):
        mean = np.asarray(matrix.mean(axis=0)).ravel()
        percentage = (
            np.asarray((matrix > 0).mean(axis=0)).ravel() * 100
        )
    else:
        mean = matrix.mean(axis=0)
        percentage = (matrix > 0).mean(axis=0) * 100

    return mean, percentage

p_mean, p_pct = calculate_stats(parental.X)
r_mean, r_pct = calculate_stats(resistant.X)

# 4. Create results table
results = pd.DataFrame({
    "gene": adata.var_names,
    "parental_mean": p_mean,
    "resistant_mean": r_mean,
    "expression_difference": r_mean - p_mean,
    "parental_percent": p_pct,
    "resistant_percent": r_pct
})

# 5. Exclude mitochondrial genes from the gene list
# This does NOT remove any cells.
mitochondrial_mask = results["gene"].str.upper().str.startswith("MT-")
results = results[~mitochondrial_mask].copy()

# 6. Retain genes detected in at least 10 cells
parental_detected = (
    results["parental_percent"] / 100 * parental.n_obs
)
resistant_detected = (
    results["resistant_percent"] / 100 * resistant.n_obs
)

results = results[
    (parental_detected + resistant_detected) >= 10
].copy()

# 7. Sort by descriptive expression difference
results = results.sort_values(
    "expression_difference",
    ascending=False
)

# 8. Save results
output_dir = Path("results/nuclear_gene_exploration")
output_dir.mkdir(parents=True, exist_ok=True)

results.to_csv(
    output_dir / "nuclear_gene_expression_comparison.csv",
    index=False
)

print("\nTop 20 increased nuclear genes:")
print(results.head(20).to_string(index=False))

print("\nTop 20 decreased nuclear genes:")
print(
    results.tail(20)
    .sort_values("expression_difference")
    .to_string(index=False)
)

print("\nTotal nuclear genes retained:", len(results))
print("\nResults saved successfully.")
