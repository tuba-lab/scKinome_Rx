
import pandas as pd

platform_file = "data/GPL13607_platform_full.txt"
matrix_file = "results/GSE90564_expression_matrix.csv"
output_file = "results/GSE90564_annotated_expression_matrix.csv"

# Read official platform annotation
with open(platform_file, "r", encoding="utf-8",
          errors="replace") as f:
    lines = f.readlines()

start = next(
    i for i, line in enumerate(lines)
    if line.strip() == "!platform_table_begin"
)

end = next(
    i for i, line in enumerate(lines[start + 1:], start + 1)
    if line.strip() == "!platform_table_end"
)

platform = pd.read_csv(
    platform_file,
    sep="\t",
    skiprows=start + 1,
    nrows=end - start - 2,
    dtype=str
)

# Read expression matrix
expression = pd.read_csv(matrix_file)

# Convert IDs to numeric
platform["ID"] = pd.to_numeric(
    platform["ID"], errors="raise"
).astype(int)

expression["FeatureNum"] = pd.to_numeric(
    expression["FeatureNum"], errors="raise"
).astype(int)

# Rename platform ID to match expression matrix
platform = platform.rename(columns={"ID": "FeatureNum"})

# Merge annotation and expression
combined = platform.merge(
    expression,
    on="FeatureNum",
    how="inner",
    validate="one_to_one"
)

# Save combined matrix
combined.to_csv(output_file, index=False)

print("\nANNOTATED EXPRESSION MATRIX")
print("=" * 60)

print("Total features:", len(combined))
print("Total columns:", len(combined.columns))
print("Unique gene symbols:", combined["GeneName"].nunique())
print("Control type counts:")
print(combined["ControlType"].value_counts().to_string())

print("\nSaved:", output_file)
print("\nCompleted successfully.")
