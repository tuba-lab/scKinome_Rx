
import pandas as pd
from pathlib import Path

# Load the transcriptome-wide nuclear gene results
input_file = (
    "results/nuclear_gene_exploration/"
    "nuclear_gene_expression_comparison.csv"
)

df = pd.read_csv(input_file)

# Identify nuclear-encoded mitochondrial translation genes
# These are candidate families, not a complete pathway annotation.
prefixes = ("MRPL", "MRPS")

mito_genes = df[
    df["gene"].str.startswith(prefixes, na=False)
].copy()

# Sort by expression difference
mito_genes = mito_genes.sort_values(
    "expression_difference"
)

print("Mitochondrial ribosomal genes identified:",
      len(mito_genes))

print("\nExpression comparison:")
print(
    mito_genes[
        [
            "gene",
            "parental_mean",
            "resistant_mean",
            "expression_difference",
            "parental_percent",
            "resistant_percent"
        ]
    ].to_string(index=False)
)

# Save results
output_dir = Path("results/mitochondrial_translation")
output_dir.mkdir(parents=True, exist_ok=True)

mito_genes.to_csv(
    output_dir / "mitochondrial_ribosomal_gene_expression.csv",
    index=False
)

print("\nResults saved successfully.")
