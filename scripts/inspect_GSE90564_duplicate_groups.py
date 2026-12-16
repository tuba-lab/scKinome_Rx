
import pandas as pd

file_path = "results/GSE90564_probe_annotation.csv"
df = pd.read_csv(file_path)

# Keep only non-control features
df = df[df["ControlType"] == 0].copy()

# Count occurrences of each ProbeName
probe_counts = df["ProbeName"].value_counts()

# Select duplicated ProbeNames
duplicated_names = probe_counts[probe_counts > 1]

print("\nDUPLICATE PROBE GROUP SUMMARY")
print("=" * 60)

print("Number of duplicated ProbeNames:", len(duplicated_names))
print("\nHow many occurrences per ProbeName:")
print(duplicated_names.value_counts().sort_index().to_string())

# Show the 10 most frequently repeated ProbeNames
top_names = duplicated_names.head(10).index

print("\nACTUAL DUPLICATE PROBE GROUPS")
print("=" * 60)

for name in top_names:
    group = df[df["ProbeName"] == name]

    print(f"\nProbeName: {name}")
    print(group[
        ["FeatureNum", "ProbeName", "SystematicName"]
    ].to_string(index=False))

# Check whether repeated ProbeNames have conflicting annotations
annotation_counts = (
    df.groupby("ProbeName")["SystematicName"].nunique()
)

conflicting = annotation_counts[annotation_counts > 1]

print("\nANNOTATION CONFLICTS")
print("=" * 60)
print("ProbeNames with multiple SystematicNames:", len(conflicting))

print("\nInspection completed.")
