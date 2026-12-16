
import gzip
from pathlib import Path
import pandas as pd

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
    "GSM2406892", "GSM2406893", "GSM2406894",
    "GSM2406895", "GSM2406896", "GSM2406897"
]

flag_columns = [
    "gIsSaturated",
    "gIsFeatNonUnifOL",
    "gIsBGNonUnifOL",
    "gIsFeatPopnOL",
    "gIsBGPopnOL"
]

results = []

for sample in samples:
    files = list(data_dir.glob(f"{sample}*.txt.gz"))

    if not files:
        print(f"File not found: {sample}")
        continue

    with gzip.open(files[0], "rt") as f:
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

    for col in flag_columns:
        df[col] = pd.to_numeric(df[col], errors="coerce").fillna(0)

    df["AnyFlag"] = df[flag_columns].gt(0).any(axis=1)

    results.append({
        "Sample": sample,
        "Total_features": len(df),
        "Saturated": int(df["gIsSaturated"].sum()),
        "Feature_nonuniform": int(df["gIsFeatNonUnifOL"].sum()),
        "Background_nonuniform": int(df["gIsBGNonUnifOL"].sum()),
        "Feature_population": int(df["gIsFeatPopnOL"].sum()),
        "Background_population": int(df["gIsBGPopnOL"].sum()),
        "Features_with_any_flag": int(df["AnyFlag"].sum()),
        "Median_background": df["gBGMedianSignal"].median(),
        "Median_processed_signal": df["gProcessedSignal"].median()
    })

    if sample == "GSM2406892":
        flagged = df[df["AnyFlag"]].copy()
        flagged.to_csv(
            "results/GSM2406892_flagged_features.csv",
            index=False
        )

report = pd.DataFrame(results)
report.to_csv("results/MDA468_six_samples_QC_comparison.csv", index=False)

print("\nMDA-MB-468 QC comparison:")
print(report.to_string(index=False))
print("\nReports saved in the results folder.")
