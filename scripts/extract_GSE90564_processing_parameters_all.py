
import gzip
from pathlib import Path
import pandas as pd

data_dir = Path("data/GSE90564_RAW")
results_dir = Path("results")
results_dir.mkdir(exist_ok=True)

selected_fields = {
    "FEPARAMS": [
        "Protocol_Name",
        "FeatureExtractor_Version",
        "DyeNorm_NormFilename",
        "DyeNorm_NormNumProbes",
        "Grid_Name"
    ],
    "STATS": [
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
}

records = []

for file_path in sorted(data_dir.glob("GSM*.txt.gz")):
    record = {"Sample": file_path.name}

    try:
        with gzip.open(file_path, "rt", errors="replace") as f:
            lines = [
                line.rstrip("\n").split("\t")
                for line in f.readlines()[:8]
            ]

        for section, fields in selected_fields.items():
            for i, row in enumerate(lines):
                if row and row[0] == section:
                    if i + 1 < len(lines) and lines[i + 1][0] == "DATA":
                        headers = row
                        values = lines[i + 1]

                        for field in fields:
                            if field in headers:
                                index = headers.index(field)
                                record[field] = (
                                    values[index]
                                    if index < len(values) else None
                                )
                    break

        records.append(record)
        print("Processed:", file_path.name)

    except Exception as e:
        print("ERROR:", file_path.name, e)

report = pd.DataFrame(records)

output = results_dir / "GSE90564_processing_parameters_all.csv"
report.to_csv(output, index=False)

print("\nTotal files processed:", len(report))
print("\nFeature Extraction versions:")
print(report["FeatureExtractor_Version"].value_counts(dropna=False))

print("\nDye normalization settings:")
print(report["DyeNorm_NormNumProbes"].value_counts(dropna=False))

print("\nGrid status:")
print(report["IsGoodGrid"].value_counts(dropna=False))

print("\nExtraction status:")
print(report["ExtractionStatus"].value_counts(dropna=False))

print("\nSaved:", output)
