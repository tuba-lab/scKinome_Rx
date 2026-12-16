import pandas as pd

df = pd.read_csv(
    "data/GSE131984_scRNA_metadata.txt",
    sep="\t"
)

print("Metadata shape:", df.shape)

print("\nOriginal sample IDs and cell counts:")
print(df["orig.ident"].value_counts(dropna=False).to_string())

print("\nFirst 15 metadata rows:")
print(df.head(15).to_string())

print("\nUnique sample IDs:")
print(sorted(df["orig.ident"].dropna().astype(str).unique()))
