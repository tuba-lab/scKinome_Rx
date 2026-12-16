
import gzip
from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt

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

df["Row"] = pd.to_numeric(df["Row"])
df["Col"] = pd.to_numeric(df["Col"])

# Count flagged features at each physical array position
grid = df.pivot_table(
    index="Row",
    columns="Col",
    values="gIsBGNonUnifOL",
    aggfunc="max",
    fill_value=0
)

plt.figure(figsize=(12, 9))
plt.imshow(grid, aspect="auto", interpolation="nearest")
plt.colorbar(label="Background non-uniformity flag")
plt.title("GSM2406892: Spatial distribution of background flags")
plt.xlabel("Array column")
plt.ylabel("Array row")
plt.tight_layout()

output = Path("results/GSM2406892_spatial_QC_heatmap.png")
plt.savefig(output, dpi=300)
plt.close()

print("Heatmap saved to:", output)
