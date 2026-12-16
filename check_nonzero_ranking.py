import pandas as pd
import numpy as np
from pathlib import Path

source = pd.read_csv("results/FCIBC02PR_vs_FCIBC02_all_genes.csv")
outdir = Path("results/pathway_enrichment")
outdir.mkdir(parents=True, exist_ok=True)

source["names"] = source["names"].astype(str).str.strip()
source = source[
    source["names"].ne("")
    & source["names"].ne("nan")
    & ~source["names"].str.startswith("MT-")
    & np.isfinite(source["scores"])
].copy()

source = source.drop_duplicates("names")
nonzero = source[source["scores"] != 0].copy()

ranking = (
    nonzero[["names", "scores"]]
    .sort_values("scores", ascending=False)
)

ranking.to_csv(
    outdir / "ranked_genes_nonzero_scores.rnk",
    sep="\t", header=False, index=False
)

print("Genes in original ranking after mitochondrial filtering:", len(source))
print("Genes with nonzero Wilcoxon scores:", len(nonzero))
print("Saved:", outdir / "ranked_genes_nonzero_scores.rnk")
print("Unique nonzero scores:", nonzero["scores"].nunique())
print("Fraction of tied nonzero scores:",
      nonzero["scores"].duplicated(keep=False).mean())
