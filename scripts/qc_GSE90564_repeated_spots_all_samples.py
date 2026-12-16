
import pandas as pd
from pathlib import Path

# Project folders
RAW_DIR = Path("data/GSE90564_RAW")
RESULTS_DIR = Path("results")
RESULTS_DIR.mkdir(exist_ok=True)

# Agilent FEATURES table columns
columns = [
    "RecordType", "FeatureNum", "Row", "Col", "SubTypeMask",
    "ControlType", "ProbeName", "SystematicName",
    "PositionX", "PositionY", "gProcessedSignal",
    "gProcessedSigError", "gMedianSignal", "gBGMedianSignal",
    "gBGPixSDev", "gIsSaturated", "gIsFeatNonUnifOL",
    "gIsBGNonUnifOL", "gIsFeatPopnOL", "gIsBGPopnOL",
    "IsManualFlag", "gBGSubSignal", "gIsPosAndSignif",
    "gIsWellAboveBG", "SpotExtentX", "gBGMeanSignal"
]

flag_columns = [
    "gIsSaturated",
    "gIsFeatNonUnifOL",
    "gIsBGNonUnifOL",
    "gIsFeatPopnOL",
    "gIsBGPopnOL"
]

results = []

# Find the 38 biological sample files
files = sorted(RAW_DIR.glob("GSM*.txt.gz"))

print("Biological sample files found:", len(files))

for file in files:
    print("Processing:", file.name)

    try:
        # Read Agilent FEATURES data
        df = pd.read_csv(
            file,
            sep="\t",
            skiprows=11,
            header=None,
            names=columns,
            dtype=str,
            low_memory=False
        )

        # Retain actual feature records
        df = df[df["RecordType"] == "DATA"].copy()

        # Keep non-control biological probes
        df = df[df["ControlType"] == "0"].copy()

        # Convert QC flags to numeric
        df[flag_columns] = df[flag_columns].apply(
            pd.to_numeric, errors="coerce"
        ).fillna(0)

        # Identify repeated physical spots
        repeated = df[df.duplicated("ProbeName", keep=False)].copy()

        # Identify flagged repeated spots
        repeated_flagged = repeated[
            repeated[flag_columns].sum(axis=1) > 0
        ]

        # Identify unflagged repeated spots
        repeated_unflagged = repeated[
            repeated[flag_columns].sum(axis=1) == 0
        ]

        # Summarize this sample
        results.append({
            "Sample": file.name,
            "Total_non_control_features": len(df),
            "Unique_ProbeNames": df["ProbeName"].nunique(),
            "Repeated_probe_groups": repeated["ProbeName"].nunique(),
            "Repeated_spot_rows": len(repeated),
            "Flagged_repeated_spots": len(repeated_flagged),
            "Unflagged_repeated_spots": len(repeated_unflagged),
            "Saturated_features": int(df["gIsSaturated"].sum()),
            "Feature_nonuniform_outliers": int(
                df["gIsFeatNonUnifOL"].sum()
            ),
            "Background_nonuniform_outliers": int(
                df["gIsBGNonUnifOL"].sum()
            ),
            "Feature_population_outliers": int(
                df["gIsFeatPopnOL"].sum()
            ),
            "Background_population_outliers": int(
                df["gIsBGPopnOL"].sum()
            ),
            "Features_with_any_flag": int(
                (df[flag_columns].sum(axis=1) > 0).sum()
            )
        })

    except Exception as e:
        print("ERROR:", file.name, e)

# Save report
report = pd.DataFrame(results)

output_file = RESULTS_DIR / "GSE90564_repeated_spots_QC_all_samples.csv"
report.to_csv(output_file, index=False)

print("\n========== QC AUDIT COMPLETE ==========")
print("Samples successfully processed:", len(report))
print("Report saved to:", output_file)

if len(report) > 0:
    print("\nQC summary:")
    print(report.to_string(index=False))
