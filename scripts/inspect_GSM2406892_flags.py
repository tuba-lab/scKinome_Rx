
import pandas as pd
from pathlib import Path

file_path = Path("results/GSM2406892_flagged_features.csv")
df = pd.read_csv(file_path)

flags = [
    "gIsSaturated",
    "gIsFeatNonUnifOL",
    "gIsBGNonUnifOL",
    "gIsFeatPopnOL",
    "gIsBGPopnOL"
]

print("\n1. Number of flagged features by QC category")
for flag in flags:
    print(f"{flag}: {int(df[flag].sum())}")

print("\n2. Features with background non-uniformity flag")
bg_nonuniform = df[df["gIsBGNonUnifOL"] == 1]

print("Number of features:", len(bg_nonuniform))
print(
    bg_nonuniform[
        ["FeatureNum", "ProbeName", "SystematicName",
         "gProcessedSignal", "gBGMedianSignal",
         "gIsFeatPopnOL", "gIsBGPopnOL"]
    ].head(20).to_string(index=False)
)

print("\n3. Unique probes among background non-uniform features:")
print(bg_nonuniform["ProbeName"].nunique())

print("\n4. Saved report:")
bg_nonuniform.to_csv(
    "results/GSM2406892_background_nonuniform_features.csv",
    index=False
)
print("results/GSM2406892_background_nonuniform_features.csv")
