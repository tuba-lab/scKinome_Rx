
import pandas as pd

file_path = "results/GSE90564_probe_annotation.csv"
df = pd.read_csv(file_path)

print("\nPROBE ANNOTATION SUMMARY")
print("=" * 55)

print("Total features:", len(df))
print("Unique ProbeNames:", df["ProbeName"].nunique())
print("Unique SystematicNames:", df["SystematicName"].nunique())

print("\nMISSING ANNOTATIONS")
print("=" * 55)

print("Missing ProbeName:", df["ProbeName"].isna().sum())
print("Missing SystematicName:", df["SystematicName"].isna().sum())

print("\nCONTROL TYPE COUNTS")
print("=" * 55)

print(df["ControlType"].value_counts(dropna=False).to_string())

print("\nMOST FREQUENT PROBE NAMES")
print("=" * 55)

duplicates = (
    df["ProbeName"]
    .value_counts()
    .loc[lambda x: x > 1]
)

print("ProbeNames occurring more than once:", len(duplicates))
print(duplicates.head(15).to_string())

print("\nANNOTATION INSPECTION COMPLETED")
