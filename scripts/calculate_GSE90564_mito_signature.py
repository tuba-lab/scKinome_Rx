
import pandas as pd
from pathlib import Path

expression_file = Path(
    "results/GSE90564_gene_level_expression.csv"
)
audit_file = Path(
    "results/GSE90564_original_76_gene_signature_audit.csv"
)

expression = pd.read_csv(expression_file)
audit = pd.read_csv(audit_file)

# Select the 75 available genes
available_genes = audit.loc[
    audit["Present_in_GSE90564"], "Gene"
].tolist()

signature_data = expression[
    expression["GeneName"].isin(available_genes)
].copy()

sample_columns = [
    c for c in expression.columns if c != "GeneName"
]

# Calculate mean and median signature expression per sample
summary = pd.DataFrame({
    "Sample": sample_columns,
    "Mean_signature_expression": [
        signature_data[c].mean() for c in sample_columns
    ],
    "Median_signature_expression": [
        signature_data[c].median() for c in sample_columns
    ]
})

output = Path(
    "results/GSE90564_mito_signature_sample_expression.csv"
)
summary.to_csv(output, index=False)

print("Available signature genes:", len(available_genes))
print("Samples:", len(sample_columns))
print(summary.to_string(index=False))
print("Saved:", output)

