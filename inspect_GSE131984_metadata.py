import pandas as pd
from pathlib import Path

print("Searching for metadata file...")

matches = list(Path(".").rglob("GSE131984_scRNA_metadata*.txt"))

if not matches:
    print("Metadata file not found in project folder.")
    print("Please check where you saved the file.")
else:
    for file in matches:
        print("\nFound:", file)

        df = pd.read_csv(file, sep="\t")

        print("\n===== GSE131984 METADATA AUDIT =====")
        print("Shape:", df.shape)
        print("\nColumns:")
        print(df.columns.tolist())

        print("\nFirst 10 rows:")
        print(df.head(10).to_string())

        print("\nUnique values:")
        for col in df.columns:
            print(f"\n{col}:")
            print("Unique values:", df[col].nunique())
            print(df[col].value_counts().head(15).to_string())