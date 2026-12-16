
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"
RESULTS = ROOT / "results"
RESULTS.mkdir(exist_ok=True)

adata = sc.read_h5ad(DATA / "GSE163836_normalized.h5ad")

candidates = pd.read_csv(
    RESULTS / "candidate_kinase_genes.csv"
)["gene"].astype(str).tolist()

# Restrict the exploratory comparison to FCIBC02 populations.
keep = adata.obs["group"].isin(["FCIBC02", "FCIBC02PR"])
sub = adata[keep].copy()

parental = sub.obs["group"].to_numpy() == "FCIBC02"
resistant = sub.obs["group"].to_numpy() == "FCIBC02PR"

rows = []

for gene in candidates:
    if gene not in sub.var_names:
        continue

    values = sub[:, gene].X
    if hasattr(values, "toarray"):
        values = values.toarray().ravel()
    else:
        values = np.asarray(values).ravel()

    p_mean = values[parental].mean()
    r_mean = values[resistant].mean()

    rows.append({
        "gene": gene,
        "parental_mean_log_normalized": p_mean,
        "resistant_mean_log_normalized": r_mean,
        "difference_resistant_minus_parental": r_mean - p_mean,
    })

result = pd.DataFrame(rows)
result = result.sort_values(
    "difference_resistant_minus_parental",
    ascending=False
)

output = RESULTS / "kinase_expression_comparison.csv"
result.to_csv(output, index=False)

print("Genes compared:", len(result))
print("\nHighest mean expression differences in resistant cells:")
print(result.head(15).to_string(index=False))
print("\nLargest negative differences:")
print(result.tail(10).to_string(index=False))
print("\nSaved:", output)
