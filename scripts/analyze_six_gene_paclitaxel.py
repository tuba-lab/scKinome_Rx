
import anndata as ad
import pandas as pd
import numpy as np
from pathlib import Path

# Load dataset and annotation
adata = ad.read_h5ad("data/paclitaxel.h5ad")

annotation = pd.read_csv(
    "results/paclitaxel_gene_annotation.csv"
)

candidate_genes = [
    "CDK4", "CDK6", "DUSP1",
    "DUSP4", "FOS", "JUN"
]

# Map symbols to Ensembl IDs
gene_map = annotation[
    annotation["gene_symbol"].isin(candidate_genes)
].drop_duplicates("gene_symbol")

results = []

for _, gene in gene_map.iterrows():

    symbol = gene["gene_symbol"]
    ensembl_id = gene["ensembl_id"]

    expression = adata[:, ensembl_id].X

    if hasattr(expression, "toarray"):
        expression = expression.toarray()

    expression = np.asarray(expression).ravel()

    temp = adata.obs[
        ["cell_type", "response"]
    ].copy()

    temp["expression"] = expression

    for (cell_line, response), group in temp.groupby(
        ["cell_type", "response"]
    ):

        results.append({
            "gene": symbol,
            "ensembl_id": ensembl_id,
            "cell_line": cell_line,
            "response": response,
            "cell_count": len(group),
            "mean_expression": group["expression"].mean(),
            "median_expression": group["expression"].median(),
            "percent_expressing": (
                group["expression"] > 0
            ).mean() * 100
        })

# Save results
output = pd.DataFrame(results)

Path("results").mkdir(exist_ok=True)

output.to_csv(
    "results/paclitaxel_six_gene_expression.csv",
    index=False
)

print("\nSix-gene expression analysis completed.")
print(output.round(4).to_string(index=False))

print(
    "\nSaved to: "
    "results/paclitaxel_six_gene_expression.csv"
)
