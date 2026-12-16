
from pathlib import Path
import pandas as pd

file_path = Path("data/GSE131984_scRNA_metadata.txt")

if not file_path.exists():
    raise FileNotFoundError(f"File not found: {file_path}")

# Read the metadata and detect its delimiter
df = pd.read_csv(file_path, sep=None, engine="python")

print("=" * 60)
print("GSE131984 METADATA AUDIT")
print("=" * 60)

print("\nDataset shape:", df.shape)

print("\nColumn names:")
print(df.columns.tolist())

print("\nFirst 10 rows:")
print(df.head(10).to_string(index=False))

# Inspect possible treatment and cell-type labels
keywords = [
    "cell", "sample", "drug", "treat", "condition",
    "response", "resistan", "batch", "orig.ident"
]

possible_columns = [
    col for col in df.columns
    if any(word in str(col).lower() for word in keywords)
]

print("\nPotentially relevant columns:")
print(possible_columns)

for col in possible_columns:
    unique_count = df[col].nunique(dropna=False)

    print(f"\n--- {col} ({unique_count} unique values) ---")
    print(df[col].value_counts(dropna=False).head(20).to_string())

# Save an untouched copy in a convenient CSV format
output = Path("results/GSE131984_metadata_audit.csv")
output.parent.mkdir(parents=True, exist_ok=True)
df.to_csv(output, index=False)

print(f"\nSaved metadata copy to: {output}")
