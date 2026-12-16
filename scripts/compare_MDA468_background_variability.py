
import gzip
from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt

data_dir = Path("data/GSE90564_RAW")
results_dir = Path("results")
results_dir.mkdir(exist_ok=True)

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
    "GSM2406892", "GSM2406893", "GSM2406894",
    "GSM2406895", "GSM2406896", "GSM2406897"
]

all_results = []
plot_data = []

for sample in samples:
    files = list(data_dir.glob(f"{sample}*.txt.gz"))

    if not files:
        print("Missing:", sample)
        continue

    with gzip.open(files[0], "rt") as f:
        df = pd.read_csv(
            f, sep="\t", skiprows=11,
            header=None, names=columns, low_memory=False
        )

    df = df[df["RecordType"] == "DATA"].copy()
    df = df[df["ControlType"].astype(str) == "0"].copy()

    df["gBGPixSDev"] = pd.to_numeric(
        df["gBGPixSDev"], errors="coerce"
    )
    df["gIsBGNonUnifOL"] = pd.to_numeric(
        df["gIsBGNonUnifOL"], errors="coerce"
    ).fillna(0)

    df = df.dropna(subset=["gBGPixSDev"])

    flagged = df[df["gIsBGNonUnifOL"] == 1]["gBGPixSDev"]
    unflagged = df[df["gIsBGNonUnifOL"] == 0]["gBGPixSDev"]

    for group, values in [
        ("Flagged", flagged),
        ("Unflagged", unflagged)
    ]:
        all_results.append({
            "Sample": sample,
            "Group": group,
            "Feature_count": len(values),
            "Median_gBGPixSDev": values.median(),
            "Mean_gBGPixSDev": values.mean(),
            "Q1": values.quantile(0.25),
            "Q3": values.quantile(0.75),
            "Maximum": values.max()
        })

        plot_data.append({
            "Sample": sample,
            "Group": group,
            "Values": values
        })

report = pd.DataFrame(all_results)
report.to_csv(
    results_dir / "MDA468_background_variability_comparison.csv",
    index=False
)

print("\nBackground pixel variability comparison:")
print(report.round(3).to_string(index=False))

# Plot flagged vs unflagged distributions
fig, axes = plt.subplots(2, 3, figsize=(16, 10))

for ax, sample in zip(axes.flat, samples):
    sample_data = [
        item for item in plot_data if item["Sample"] == sample
    ]

    values = [item["Values"] for item in sample_data]
    labels = [item["Group"] for item in sample_data]

    ax.boxplot(values, tick_labels=labels, showfliers=False)
    ax.set_title(sample)
    ax.set_ylabel("gBGPixSDev")
    ax.set_yscale("symlog", linthresh=1)

plt.suptitle(
    "Background pixel variability: flagged vs unflagged features",
    fontsize=14
)
plt.tight_layout()

plt.savefig(
    results_dir / "MDA468_background_variability_boxplots.png",
    dpi=300,
    bbox_inches="tight"
)
plt.close()

print("\nBoth reports saved in the results folder.")
