
import pandas as pd

platform_file = "data/GPL13607_platform_full.txt"
matrix_file = "results/GSE90564_expression_matrix.csv"

# Read platform table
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
matrix = pd.read_csv(matrix_file)

# Clean and convert identifiers
platform["ID"] = pd.to_numeric(
    platform["ID"], errors="coerce"
)

matrix["FeatureNum"] = pd.to_numeric(
    matrix["FeatureNum"], errors="coerce"
)

platform_ids = set(platform["ID"].dropna())
feature_ids = set(matrix["FeatureNum"].dropna())

print("\nPLATFORM MAPPING VALIDATION")
print("=" * 60)

print("Platform records:", len(platform))
print("Expression features:", len(matrix))

print("Unique platform IDs:", len(platform_ids))
print("Unique expression IDs:", len(feature_ids))

print("Matched IDs:", len(platform_ids & feature_ids))
print("Platform IDs missing in expression:",
      len(platform_ids - feature_ids))
print("Expression IDs missing in platform:",
      len(feature_ids - platform_ids))

print("Duplicate platform IDs:",
      platform["ID"].duplicated().sum())

print("Duplicate expression FeatureNums:",
      matrix["FeatureNum"].duplicated().sum())

print("\nGENE ANNOTATION SUMMARY")
print("=" * 60)

print("Annotated gene symbols:",
      platform["GeneName"].notna().sum())

print("Unique gene symbols:",
      platform["GeneName"].nunique())

print("Missing gene symbols:",
      platform["GeneName"].isna().sum())

print("\nValidation completed.")
