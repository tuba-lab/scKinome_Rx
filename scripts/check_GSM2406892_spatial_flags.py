
import gzip
from pathlib import Path
import pandas as pd

file_path = Path("data/GSE90564_RAW/GSM2406892_MDA-468_P1.txt.gz")

columns = [
    "RecordType", "FeatureNum", "Row", "Col", "SubTypeMask",
    "ControlType", "ProbeName", "SystematicName", "PositionX",
    "PositionY", "gProcessedSignal", "gProcessedSigError",
    "gMedianSignal", "gBGMedianSignal", "gBGPixSDev",
    "gIsSaturated", "gIsFeatNonUnifOL", "gIsBGNonUnifOL",
    "gIsFeatPopnOL", "gIsBGPopnOL", "IsManualFlag",
    "gBGSubSignal", "gIsPosAndSignif", "gIsWellAboveBG",
    "SpotExtentX", "gBGMeanSignal"
]

with gzip.open(file_path, "rt") as f:
    df = pd.read_csv(
        f, sep="\t", skiprows=11,
        header=None, names=columns, low_memory=False
    )

df = df[df["RecordType"] == "DATA"].copy()
df = df[df["ControlType"].astype(str) == "0"].copy()

df["gIsBGNonUnifOL"] = pd.to_numeric(
    df["gIsBGNonUnifOL"], errors="coerce"
).fillna(0)

flagged = df[df["gIsBGNonUnifOL"] == 1].copy()

print("Total non-control features:", len(df))
print("Background non-uniform features:", len(flagged))

print("\n1. Flagged features by array row:")
print(flagged.groupby("Row").size().sort_values(ascending=False).head(15))

print("\n2. Flagged features by array column:")
print(flagged.groupby("Col").size().sort_values(ascending=False).head(15))

print("\n3. Flagged features by array quadrant:")
row_mid = df["Row"].median()
col_mid = df["Col"].median()

flagged["Quadrant"] = (
    (flagged["Row"] > row_mid).astype(str)
    + "_"
    + (flagged["Col"] > col_mid).astype(str)
)

print(flagged["Quadrant"].value_counts())

flagged.to_csv(
    "results/GSM2406892_spatial_background_flags.csv",
    index=False
)

print("\nSpatial flag report saved.")
