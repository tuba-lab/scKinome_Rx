
import pandas as pd
from pathlib import Path

signature_file = Path(
    "results/mitochondrial_translation/"
    "mitochondrial_ribosomal_gene_expression.csv"
)

expression_file = Path(
    "results/GSE90564_gene_level_expression.csv"
)

# Load original frozen signature and GSE90564 genes
signature = pd.read_csv(signature_file)
expression = pd.read_csv(expression_file, usecols=["GeneName"])

original_genes = signature["gene"].astype(str).str.strip()
available_genes = set(
    expression["GeneName"].astype(str).str.strip()
)

# Exact matching only; do not silently alter gene symbols
present = [g for g in original_genes if g in available_genes]
missing = [g for g in original_genes if g not in available_genes]

print("Original signature:", len(original_genes))
print("Present in GSE90564:", len(present))
print("Missing from GSE90564:", len(missing))
print("Coverage:", round(100 * len(present) / len(original_genes), 2), "%")

print("\nPresent genes:")
print(", ".join(present))

print("\nMissing genes:")
print(", ".join(missing))

print("\nMRPS17.1 exact match:", "MRPS17.1" in available_genes)

# Save audit
audit = pd.DataFrame({
    "Gene": original_genes,
    "Present_in_GSE90564": [
        g in available_genes for g in original_genes
    ]
})

output = Path(
    "results/GSE90564_original_76_gene_signature_audit.csv"
)
audit.to_csv(output, index=False)

print("\nSaved:", output)
