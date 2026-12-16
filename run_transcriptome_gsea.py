
import pandas as pd
import gseapy as gp
from pathlib import Path

# 1. Load ranked genes
input_file = (
    "results/nuclear_gene_exploration/"
    "ranked_nuclear_genes.rnk"
)

ranked = pd.read_csv(
    input_file,
    sep="\t",
    header=None,
    names=["gene", "score"]
)

# Remove missing values and duplicate genes
ranked = ranked.dropna()
ranked = ranked.drop_duplicates(subset="gene")

# Sort from highest to lowest
ranked = ranked.sort_values("score", ascending=False)

# 2. Define pathway databases
gene_sets = [
    "GO_Biological_Process_2023",
    "KEGG_2021_Human",
    "Reactome_2022"
]

# 3. Create output folder
output_dir = Path("results/transcriptome_gsea")
output_dir.mkdir(parents=True, exist_ok=True)

# 4. Run GSEA separately for each database
for database in gene_sets:

    print(f"\nRunning GSEA: {database}")

    result = gp.prerank(
        rnk=ranked,
        gene_sets=database,
        min_size=10,
        max_size=500,
        permutation_num=1000,
        outdir=None,
        seed=42,
        verbose=True
    )

    # Save complete results
    safe_name = database.replace("/", "_")

    output_file = output_dir / f"{safe_name}_GSEA.csv"

    result.res2d.to_csv(output_file, index=False)

    print("Results saved:", output_file)

    # Display top pathways
    print("\nTop enriched pathways:")
    print(result.res2d.head(10).to_string(index=False))

print("\nAll GSEA analyses completed!")
