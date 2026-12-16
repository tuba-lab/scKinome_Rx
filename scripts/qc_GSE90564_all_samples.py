
import gzip
import os
import glob
import pandas as pd
import numpy as np

# Project paths
data_folder = "data/GSE90564_RAW"
output_folder = "results"

os.makedirs(output_folder, exist_ok=True)

files = sorted(
    glob.glob(os.path.join(data_folder, "GSM*.txt.gz"))
)

print("GSE90564 ALL-SAMPLE QC")
print("======================")
print("Files found:", len(files))

if len(files) != 38:
    raise ValueError(
        f"Expected 38 sample files, but found {len(files)}"
    )

qc_results = []

for file_path in files:

    filename = os.path.basename(file_path)

    print(f"\nProcessing: {filename}")

    with gzip.open(file_path, "rt", encoding="utf-8") as f:
        lines = f.readlines()

    # Find FEATURES section
    feature_start = next(
        (
            i for i, line in enumerate(lines)
            if line.startswith("FEATURES")
        ),
        None
    )

    if feature_start is None:
        print("WARNING: FEATURES section missing.")
        continue

    columns = (
        lines[feature_start]
        .rstrip("\n")
        .split("\t")[1:]
    )

    records = []

    for line in lines[feature_start + 1:]:

        parts = line.rstrip("\n").split("\t")

        if not parts or parts[0] != "DATA":
            break

        records.append(parts[1:])

    df = pd.DataFrame(records, columns=columns)

    # Convert QC columns to numeric
    qc_flags = [
        "gIsSaturated",
        "gIsFeatNonUnifOL",
        "gIsBGNonUnifOL",
        "gIsFeatPopnOL",
        "gIsBGPopnOL",
        "gIsWellAboveBG"
    ]

    for col in qc_flags:
        df[col] = pd.to_numeric(df[col], errors="coerce")

    signal = pd.to_numeric(
        df["gProcessedSignal"], errors="coerce"
    )

    total = len(df)

    result = {
        "Sample": filename,
        "GEO_ID": filename.split("_")[0],
        "Total_Probes": total,
        "Valid_Processed_Signals": signal.notna().sum(),
        "Signal_Median": signal.median(),
        "Signal_Mean": signal.mean(),
        "Signal_Min": signal.min(),
        "Signal_Max": signal.max(),
    }

    # Calculate QC flag counts and percentages
    for col in qc_flags:

        count = int(df[col].fillna(0).eq(1).sum())

        result[col + "_Count"] = count
        result[col + "_Percent"] = (
            count / total * 100 if total else np.nan
        )

    qc_results.append(result)

# Create final report
qc_df = pd.DataFrame(qc_results)

output_file = os.path.join(
    output_folder,
    "GSE90564_all_samples_QC.csv"
)

qc_df.to_csv(output_file, index=False)

print("\n======================")
print("QC COMPLETED")
print("======================")

print("\nSamples processed:", len(qc_df))

print("\nKey QC summary:")
print(
    qc_df[
        [
            "GEO_ID",
            "Total_Probes",
            "gIsSaturated_Percent",
            "gIsFeatNonUnifOL_Percent",
            "gIsBGNonUnifOL_Percent",
            "gIsWellAboveBG_Percent"
        ]
    ].to_string(index=False)
)

print("\nReport saved to:")
print(output_file)
