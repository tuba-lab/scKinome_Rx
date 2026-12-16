
import pandas as pd
from pathlib import Path

# Load transcriptome-wide results
input_file = (
    "results/nuclear_gene_exploration/"
    "nuclear_gene_expression_comparison.csv"
)

df = pd.read_csv(input_file)

# Remove duplicate or missing gene symbols
df = df.dropna(subset=["gene", "expression_difference"])
df = df.drop_duplicates(subset="gene")

# Sort genes by expression difference
df = df.sort_values(
    "expression_difference",
    ascending=False
)

# Prepare GSEA ranking file
ranked = df[["gene", "expression_difference"]].copy()

ranked.to_csv(
    "results/nuclear_gene_exploration/"
    "ranked_nuclear_genes.rnk",
    sep="\t",
    index=False,
    header=False
)

print("Ranked gene list prepared.")
print("Total genes:", len(ranked))

print("\nHighest ranked genes:")
print(ranked.head(10).to_string(index=False))

print("\nLowest ranked genes:")
print(ranked.tail(10).to_string(index=False))
