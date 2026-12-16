
import gzip
import pandas as pd
import os

file_path = (
    "data/GSE90564_RAW/"
    "GSM2406860_BT20_P1_N_4.txt.gz"
)

with gzip.open(file_path, "rt", encoding="utf-8") as f:
    lines = f.readlines()

start = next(
    i for i, line in enumerate(lines)
    if line.startswith("FEATURES")
)

columns = lines[start].rstrip("\n").split("\t")[1:]
records = []

for line in lines[start + 1:]:
    parts = line.rstrip("\n").split("\t")

    if not parts or parts[0] != "DATA":
        break

    records.append(parts[1:])

df = pd.DataFrame(records, columns=columns)

# Keep biological/non-control features
df = df[df["ControlType"] == "0"].copy()

df["Row"] = pd.to_numeric(df["Row"])
df["Col"] = pd.to_numeric(df["Col"])
df["FeatureNum"] = pd.to_numeric(df["FeatureNum"])

# Find duplicated ProbeNames
counts = df["ProbeName"].value_counts()
duplicate_names = counts[counts > 1]

print("\nDUPLICATE FEATURE POSITION INSPECTION")
print("=" * 65)

print("Duplicated ProbeNames:", len(duplicate_names))

# Inspect representative groups
for name in list(duplicate_names.head(5).index):

    group = df[df["ProbeName"] == name]

    print(f"\nProbeName: {name}")
    print("Number of features:", len(group))

    print(
        group[
            ["FeatureNum", "ProbeName",
             "SystematicName", "Row", "Col"]
        ].to_string(index=False)
    )

# Save complete position mapping
df[
    ["FeatureNum", "ProbeName",
     "SystematicName", "Row", "Col"]
].to_csv(
    "results/GSE90564_feature_positions.csv",
    index=False
)

print("\nSaved: results/GSE90564_feature_positions.csv")
print("\nInspection completed.")
