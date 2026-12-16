
import pandas as pd
import gseapy as gp
from pathlib import Path

ranking_file = (
    "results/pathway_enrichment/rank_by_logfoldchange.rnk"
)
output_dir = Path("results/pathway_enrichment")
output_dir.mkdir(parents=True, exist_ok=True)

ranking = pd.read_csv(
    ranking_file,
    sep="\t",
    header=None,
    names=["gene", "logfoldchange"]
)

print("Genes:", len(ranking))
print("Running Reactome enrichment with log fold change...")

result = gp.prerank(
    rnk=ranking,
    gene_sets="Reactome_2022",
    min_size=10,
    max_size=500,
    permutation_num=1000,
    outdir=None,
    seed=42,
    verbose=True
)

res = result.res2d.copy()
res.to_csv(
    output_dir / "Reactome_logFC_all_results.csv",
    index=False
)

res["FDR q-val"] = pd.to_numeric(
    res["FDR q-val"], errors="coerce"
)

top = res.sort_values("FDR q-val")
top.head(20).to_csv(
    output_dir / "Reactome_logFC_top20.csv",
    index=False
)

print("\nTop 15 pathways:")
print(
    top[["Term", "NES", "NOM p-val", "FDR q-val", "Lead_genes"]]
    .head(15)
    .to_string(index=False)
)

print("\nSaved: results/pathway_enrichment/Reactome_logFC_all_results.csv")
