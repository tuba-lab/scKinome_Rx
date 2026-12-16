
import gzip
from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt

data_dir = Path("data/GSE90564_RAW")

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

samples = [
    ("GSM2406892", "Parental 1"),
    ("GSM2406893", "Parental 2"),
    ("GSM2406894", "Parental 3"),
    ("GSM2406895", "Resistant 1"),
    ("GSM2406896", "Resistant 2"),
    ("GSM2406897", "Resistant 3")
]

fig, axes = plt.subplots(2, 3, figsize=(18, 12))

for ax, (sample, label) in zip(axes.flat, samples):
    files = list(data_dir.glob(f"{sample}*.txt.gz"))

    if not files:
        ax.set_title(f"{label}: file not found")
        ax.axis("off")
        continue

    with gzip.open(files[0], "rt") as f:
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

    grid = df.pivot_table(
        index="Row",
        columns="Col",
        values="gIsBGNonUnifOL",
        aggfunc="max",
        fill_value=0
    )

    ax.imshow(grid, aspect="auto", interpolation="nearest",
              vmin=0, vmax=1, cmap="viridis")

    flagged_count = int(df["gIsBGNonUnifOL"].sum())
    ax.set_title(f"{sample}\n{label} | Flags: {flagged_count}")
    ax.set_xlabel("Array column")
    ax.set_ylabel("Array row")

plt.suptitle(
    "MDA-MB-468: Spatial distribution of background non-uniformity flags",
    fontsize=15
)
plt.tight_layout()

output = Path("results/MDA468_all_spatial_QC_heatmaps.png")
plt.savefig(output, dpi=300, bbox_inches="tight")
plt.close()

print("All six heatmaps saved to:", output)
