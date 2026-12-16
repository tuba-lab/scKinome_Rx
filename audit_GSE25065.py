
import pandas as pd
from pathlib import Path
import gzip

file_path = Path("data/GSE25065_series_matrix.txt.gz")

metadata = {}

print("Reading GSE25065 metadata...")

with gzip.open(file_path, "rt", encoding="utf-8", errors="replace") as file:
    for line in file:
        if line.startswith("!series_matrix_table_begin"):
            break

        if line.startswith("!Sample_"):
            parts = line.rstrip("\n").split("\t")
            field = parts[0].replace("!Sample_", "")
            values = [x.strip().strip('"') for x in parts[1:]]
            metadata[field] = values

df = pd.DataFrame(metadata)

print("\n========== GSE25065 AUDIT ==========")
print("Total samples:", len(df))

for column in df.columns:
    if any(word in column.lower() for word in [
        "geo_accession",
        "title",
        "source_name",
        "characteristics",
        "description",
        "treatment_protocol"
    ]):
        print(f"\n--- {column} ---")
        for value in df[column].dropna().unique():
            print(value)

output = Path("results/GSE25065_sample_metadata.csv")
output.parent.mkdir(parents=True, exist_ok=True)
df.to_csv(output, index=False)

print("\nMetadata saved:", output.resolve())
print("========== COMPLETE ==========")
