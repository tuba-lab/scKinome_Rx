
import pandas as pd
import numpy as np

matrix = pd.read_csv(
    "results/GSE90564_expression_matrix.csv"
)

annotation = pd.read_csv(
    "results/GSE90564_probe_annotation.csv"
)

# Keep non-control features
annotation = annotation[
    annotation["ControlType"] == 0
].copy()

# Merge feature annotations with expression values
data = annotation.merge(
    matrix,
    on="FeatureNum",
    how="inner"
)

sample_columns = [
    col for col in matrix.columns
    if col != "FeatureNum"
]

# Select duplicated ProbeNames
counts = data["ProbeName"].value_counts()
duplicate_names = counts[counts > 1].index

duplicate_data = data[
    data["ProbeName"].isin(duplicate_names)
].copy()

print("\nDUPLICATE EXPRESSION INSPECTION")
print("=" * 60)

print("Duplicated ProbeNames:", len(duplicate_names))
print("Features involved:", len(duplicate_data))

# Compare expression values within each ProbeName
results = []

for name, group in duplicate_data.groupby("ProbeName"):

    values = group[sample_columns].to_numpy(dtype=float)

    mean_values = np.mean(values, axis=0)
    std_values = np.std(values, axis=0)

    valid = mean_values != 0

    if valid.any():
        cv = np.mean(
            std_values[valid] / np.abs(mean_values[valid])
        ) * 100
    else:
        cv = np.nan

    results.append({
        "ProbeName": name,
        "Feature_Count": len(group),
        "Mean_Within_Group_CV_Percent": cv,
        "SystematicName_Count":
            group["SystematicName"].nunique()
    })

summary = pd.DataFrame(results)

print("\nDUPLICATE GROUP SIZE COUNTS")
print("=" * 60)
print(summary["Feature_Count"].value_counts().sort_index())

print("\nWITHIN-GROUP EXPRESSION VARIABILITY")
print("=" * 60)
print(summary[
    "Mean_Within_Group_CV_Percent"
].describe().round(3))

print("\nTEN-FEATURE EXAMPLES")
print("=" * 60)

ten_feature = summary[
    summary["Feature_Count"] == 10
].head(5)

print(ten_feature.to_string(index=False))

print("\nTWO-FEATURE EXAMPLES")
print("=" * 60)

two_feature = summary[
    summary["Feature_Count"] == 2
].head(5)

print(two_feature.to_string(index=False))

summary.to_csv(
    "results/GSE90564_duplicate_expression_summary.csv",
    index=False
)

print("\nSaved duplicate expression summary.")
