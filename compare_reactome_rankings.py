
import pandas as pd
from pathlib import Path
import gseapy as gp

outdir = Path("results/pathway_enrichment")
outdir.mkdir(parents=True, exist_ok=True)

rankings = {
    "full": outdir / "ranked_genes_non_mito.rnk",
    "nonzero": outdir / "ranked_genes_nonzero_scores.rnk",
}

all_results = []

for label, filepath in rankings.items():
    print(f"\nRunning Reactome GSEA: {label}")

    ranking = pd.read_csv(
        filepath, sep="\t", header=None,
        names=["gene", "score"]
    )

    result = gp.prerank(
        rnk=ranking,
        gene_sets="Reactome_2022",
        min_size=10,
        max_size=500,
        permutation_num=1000,
        seed=42,
        outdir=None,
        verbose=False
    )

    res = result.res2d.copy()
    res["ranking"] = label
    all_results.append(res)

combined = pd.concat(all_results, ignore_index=True)
combined.to_csv(outdir / "Reactome_ranking_comparison.csv", index=False)

combined["FDR q-val"] = pd.to_numeric(
    combined["FDR q-val"], errors="coerce"
)

for label in rankings:
    subset = combined[combined["ranking"] == label]
    significant = subset[subset["FDR q-val"] < 0.05]

    print(f"\n{label.upper()} ranking")
    print("Pathways tested:", len(subset))
    print("Pathways with FDR < 0.05:", len(significant))

    print(
        significant[
            ["Term", "NES", "FDR q-val"]
        ].sort_values("FDR q-val").head(10).to_string(index=False)
    )

print("\nSaved comparison to:", outdir / "Reactome_ranking_comparison.csv")
