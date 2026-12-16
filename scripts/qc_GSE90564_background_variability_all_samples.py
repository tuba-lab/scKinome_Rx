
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

qc_results = []
plot_data = []

files = sorted(data_dir.glob("GSM*.txt.gz"))

for file_path in files:

    sample = file_path.name.split("_")[0]

    # Skip platform annotation file, if present
    if not sample.startswith("GSM"):
        continue

    print("Processing:", sample)

    try:
        with gzip.open(file_path, "rt") as f:
            df = pd.read_csv(
                f,
                sep="\t",
                skiprows=11,
                header=None,
                names=columns,
                low_memory=False
            )

        df = df[df["RecordType"] == "DATA"].copy()
        df = df[df["ControlType"].astype(str) == "0"].copy()

        for col in ["gBGPixSDev", "gIsBGNonUnifOL"]:
            df[col] = pd.to_numeric(df[col], errors="coerce")

        df = df.dropna(subset=["gBGPixSDev", "gIsBGNonUnifOL"])

        flagged = df[df["gIsBGNonUnifOL"] == 1]["gBGPixSDev"]
        unflagged = df[df["gIsBGNonUnifOL"] == 0]["gBGPixSDev"]

        total = len(df)

        qc_results.append({
            "Sample": sample,
            "Total_features": total,
            "Flagged_count": len(flagged),
            "Unflagged_count": len(unflagged),
            "Flagged_percent": len(flagged) / total * 100,
            "Flagged_median_gBGPixSDev": flagged.median(),
            "Unflagged_median_gBGPixSDev": unflagged.median(),
            "Flagged_mean_gBGPixSDev": flagged.mean(),
            "Unflagged_mean_gBGPixSDev": unflagged.mean(),
            "Flagged_max_gBGPixSDev": flagged.max()
        })

        plot_data.append({
            "Sample": sample,
            "Flagged": flagged,
            "Unflagged": unflagged
        })

    except Exception as e:
        print("ERROR:", sample, e)

report = pd.DataFrame(qc_results)

report.to_csv(
    results_dir / "GSE90564_background_variability_all_samples.csv",
    index=False
)

print("\nALL-SAMPLE BACKGROUND VARIABILITY REPORT")
print(report.round(3).to_string(index=False))

print("\nSamples successfully processed:", len(report))

# Plot flagged vs unflagged distributions across samples
fig, axes = plt.subplots(4, 2, figsize=(15, 20))
axes = axes.flatten()

for ax, item in zip(axes, plot_data):
    ax.boxplot(
        [item["Flagged"], item["Unflagged"]],
        tick_labels=["Flagged", "Unflagged"],
        showfliers=False
    )
    ax.set_title(item["Sample"])
    ax.set_ylabel("gBGPixSDev")
    ax.set_yscale("symlog", linthresh=1)

for ax in axes[len(plot_data):]:
    ax.axis("off")

plt.suptitle(
    "GSE90564: Background pixel variability across all samples",
    fontsize=15
)
plt.tight_layout()

plt.savefig(
    results_dir / "GSE90564_background_variability_all_samples.png",
    dpi=300,
    bbox_inches="tight"
)
plt.close()

print("\nSaved:")
print("results/GSE90564_background_variability_all_samples.csv")
print("results/GSE90564_background_variability_all_samples.png")
