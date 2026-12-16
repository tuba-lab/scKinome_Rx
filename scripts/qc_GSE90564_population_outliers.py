
import pandas as pd

file_path = "results/GSE90564_all_samples_QC.csv"
df = pd.read_csv(file_path)

columns = [
    "Sample",
    "gIsFeatPopnOL_Count",
    "gIsFeatPopnOL_Percent",
    "gIsBGPopnOL_Count",
    "gIsBGPopnOL_Percent"
]

print("\nFEATURE POPULATION OUTLIERS")
print("=" * 65)

print(
    df.sort_values(
        "gIsFeatPopnOL_Percent",
        ascending=False
    )[columns[:3]].head(10).to_string(index=False)
)

print("\nBACKGROUND POPULATION OUTLIERS")
print("=" * 65)

print(
    df.sort_values(
        "gIsBGPopnOL_Percent",
        ascending=False
    )[["Sample", "gIsBGPopnOL_Count",
       "gIsBGPopnOL_Percent"]].head(10).to_string(index=False)
)

print("\nQC inspection completed.")
