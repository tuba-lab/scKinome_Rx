
import pandas as pd

file_path = "results/GSE90564_all_samples_QC.csv"

df = pd.read_csv(file_path)

print("\nSAMPLES WITH HIGHER BACKGROUND OUTLIERS")
print("=" * 55)

cols = [
    "Sample",
    "gIsBGNonUnifOL_Count",
    "gIsBGNonUnifOL_Percent",
    "gIsWellAboveBG_Percent",
    "Signal_Median"
]

print(
    df.sort_values(
        "gIsBGNonUnifOL_Percent",
        ascending=False
    )[cols].head(10).to_string(index=False)
)

print("\nMDA-MB-468 SAMPLE COMPARISON")
print("=" * 55)

mda468 = df[df["Sample"].str.contains("MDA-468")]

print(
    mda468[
        [
            "Sample",
            "gIsBGNonUnifOL_Percent",
            "gIsFeatNonUnifOL_Percent",
            "gIsWellAboveBG_Percent",
            "Signal_Median",
            "Signal_Mean"
        ]
    ].to_string(index=False)
)

print("\nQC inspection completed.")
