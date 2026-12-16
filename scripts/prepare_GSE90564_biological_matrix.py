
import pandas as pd

input_file = "results/GSE90564_annotated_expression_matrix.csv"

df = pd.read_csv(input_file)

# Keep non-control features only
biological = df[
    pd.to_numeric(df["ControlType"], errors="coerce") == 0
].copy()

# Identify expression columns
annotation_columns = [
    "FeatureNum", "ProbeName", "GB_ACC", "ControlType",
    "accessions", "GeneName", "Description",
    "chr_coord", "SEQUENCE", "SPOT_ID"
]

expression_columns = [
    col for col in biological.columns
    if col not in annotation_columns
]

# Calculate gene annotation statistics
gene_counts = biological["GeneName"].value_counts()

print("\nBIOLOGICAL EXPRESSION MATRIX")
print("=" * 60)

print("Total biological features:", len(biological))
print("Expression samples:", len(expression_columns))
print("Unique gene symbols:", biological["GeneName"].nunique())

print("\nGENE MAPPING SUMMARY")
print("=" * 60)

print("Genes represented by one feature:",
      (gene_counts == 1).sum())

print("Genes represented by multiple features:",
      (gene_counts > 1).sum())

print("Maximum features mapping to one gene:",
      gene_counts.max())

print("\nTOP 15 GENES WITH MOST FEATURES")
print("=" * 60)

print(gene_counts.head(15).to_string())

# Save biological-only matrix
biological.to_csv(
    "results/GSE90564_biological_expression_matrix.csv",
    index=False
)

gene_counts.rename("Feature_Count").to_csv(
    "results/GSE90564_gene_feature_counts.csv"
)

print("\nSaved:")
print("results/GSE90564_biological_expression_matrix.csv")
print("results/GSE90564_gene_feature_counts.csv")

print("\nPreparation completed.")
