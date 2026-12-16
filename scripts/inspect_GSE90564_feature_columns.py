import gzip
import pandas as pd

file_path = "data/GSE90564_RAW/GSM2406860_BT20_P1_N_4.txt.gz"

print("Reading Agilent sample...")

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

print("\nNumber of probes:", len(df))
print("Number of columns:", len(df.columns))

flags = [
    "gIsSaturated",
    "gIsFeatNonUnifOL",
    "gIsBGNonUnifOL",
    "gIsFeatPopnOL",
    "gIsBGPopnOL",
    "gIsWellAboveBG"
]

print("\nQUALITY CONTROL")

for col in flags:
    if col in df.columns:
        print(f"\n{col}")
        print(df[col].value_counts(dropna=False))

print("\nPROCESSED SIGNAL")
print(pd.to_numeric(
    df["gProcessedSignal"], errors="coerce"
).describe())

print("\nInspection completed successfully.")
