
import gzip
from pathlib import Path

data_dir = Path("data/GSE90564_RAW")
sample_file = next(data_dir.glob("GSM2406860*.txt.gz"))

with gzip.open(sample_file, "rt", errors="replace") as f:
    lines = [line.rstrip("\n").split("\t") for line in f.readlines()[:8]]

def extract_section(lines, section_name, selected_fields):
    header = None
    values = None

    for i, row in enumerate(lines):
        if row and row[0] == section_name:
            header = row
            if i + 1 < len(lines) and lines[i + 1][0] == "DATA":
                values = lines[i + 1]
            break

    print(f"\n========== {section_name} ==========")

    if header is None or values is None:
        print("Section or values not found.")
        return

    for field in selected_fields:
        if field in header:
            index = header.index(field)
            value = values[index] if index < len(values) else "Missing"
            print(f"{field}: {value}")
        else:
            print(f"{field}: Not available")

extract_section(
    lines,
    "FEPARAMS",
    [
        "Protocol_Name",
        "Protocol_date",
        "FeatureExtractor_Version",
        "DyeNorm_NormFilename",
        "DyeNorm_NormNumProbes",
        "Grid_Name"
    ]
)

extract_section(
    lines,
    "STATS",
    [
        "gOffsetUsed",
        "gLocalBGInlierAve",
        "gGlobalBGInlierAve",
        "gSpatialDetrendRMSFit",
        "gSpatialDetrendRMSFilteredMinusFit",
        "gSpatialDetrendSurfaceArea",
        "gMultDetrendRMSFit",
        "gPercentileIntensityProcessedSignal",
        "gNonCtrl50PrcntNetSig",
        "gNonCtrl50PrcntBGSubSig",
        "gMedPrcntCVProcSignal",
        "gNumSatFeat",
        "IsGoodGrid",
        "ExtractionStatus"
    ]
)

print("\nInspection completed.")
