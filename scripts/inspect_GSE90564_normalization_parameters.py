
import gzip
import glob
import os
import pandas as pd

raw_folder = "data/GSE90564_RAW"
files = sorted(glob.glob(os.path.join(raw_folder, "GSM*.txt.gz")))

# Parameters we specifically want to investigate
wanted = [
    "DyeNorm_NormFilename",
    "DyeNorm_NormNumProbes",
    "FeatureExtractor_Version",
    "gSpatialDetrendRMSFit",
    "gSpatialDetrendRMSFilteredMinusFit",
    "gNumSatFeat",
    "gNumFeatureNonUnifOL",
    "gNumNonUnifBGOL",
    "gNumPopnOL",
    "gNumPopnBGOL",
    "IsGoodGrid",
    "ExtractionStatus",
    "gNonCtrlNumWellAboveBG",
    "TotalNumFeatures"
]

results = []

for file_path in files:

    filename = os.path.basename(file_path)
    extracted = {}

    current_section = None
    headers = None

    with gzip.open(
        file_path, "rt", encoding="utf-8", errors="replace"
    ) as f:

        for line in f:

            parts = line.rstrip("\r\n").split("\t")

            if not parts:
                continue

            section = parts[0].strip()

            # Identify the section containing parameter names
            if section in ["FEPARAMS", "STATS"]:
                current_section = section
                headers = parts[1:]
                continue

            # Read the DATA row corresponding to that section
            if section == "DATA" and current_section in [
                "FEPARAMS", "STATS"
            ] and headers is not None:

                values = parts[1:]

                for key, value in zip(headers, values):
                    extracted[key.strip()] = value.strip()

                current_section = None
                headers = None

    row = {"Sample": filename}

    for key in wanted:
        row[key] = extracted.get(key, "")

    results.append(row)

    print("\n", filename)
    print("-" * 60)

    for key in wanted:
        print(f"{key}: {row[key]}")

# Save extracted values
output = pd.DataFrame(results)

os.makedirs("results", exist_ok=True)

output.to_csv(
    "results/GSE90564_normalization_parameters_corrected.csv",
    index=False
)

print("\nSUMMARY")
print("=" * 60)
print("Files inspected:", len(output))
print("Samples with extracted parameters:",
      output["IsGoodGrid"].ne("").sum())

print("\nSaved:")
print("results/GSE90564_normalization_parameters_corrected.csv")
