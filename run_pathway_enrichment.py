
import pandas as pd
import numpy as np
import gseapy as gp
from pathlib import Path

input_file = "results/FCIBC02PR_vs_FCIBC02_all_genes.csv"
output_dir = Path("results/pathway_enrichment")
output_dir.mkdir(parents=True, exist_ok=True)

df = pd.read_csv(input_file)

# Use the differential-expression statistic for ranking.
# Exclude mitochondrial genes for a sensitivity analysis.
df["names"] = df["names"].astype(str).str.strip()
df = df.dropna(subset=["names", "scores"])
df = df[np.isfinite(df["scores"])]
df = df[~df["names"].str.startswith("MT-")]

# Remove duplicated gene symbols, if any.
df = (
    df.sort_values("scores", ascending=False)
      .drop_duplicates(subset="names")
)

ranked = df[["names", "scores"]].sort_values(
    "scores", ascending=False
)

ranked.to_csv(
    output_dir / "ranked_genes_non_mito.rnk",
    sep="\t", header=False, index=False
)

print("Genes ranked:", len(ranked))
print("Running Reactome pathway enrichment...")

# Human Reactome pathways; GSEApy retrieves the library online.
result = gp.prerank(
    rnk=ranked,
    gene_sets="Reactome_2022",
    min_size=10,
    max_size=500,
    permutation_num=1000,
    outdir=None,
    seed=42,
    verbose=True
)

res = result.res2d.copy()
res.to_csv(output_dir / "Reactome_all_results.csv", index=False)

# Display the strongest results by FDR
if "FDR q-val" in res.columns:
    res["FDR q-val"] = pd.to_numeric(
        res["FDR q-val"], errors="coerce"
    )
    top = res.sort_values("FDR q-val")
else:
    top = res

top.head(20).to_csv(
    output_dir / "Reactome_top20.csv", index=False
)

print("\nTop pathway results:")
print(top.head(15).to_string(index=False))
print("\nSaved results in:", output_dir)
