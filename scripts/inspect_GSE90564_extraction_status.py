
import pandas as pd

file_path = "results/GSE90564_processing_parameters_all.csv"

df = pd.read_csv(file_path)

print("\nSamples with ExtractionStatus = 1")

cols = [
    "Sample",
    "ExtractionStatus",
    "IsGoodGrid",
    "gNumSatFeat",
    "gSpatialDetrendRMSFit",
    "gSpatialDetrendRMSFilteredMinusFit",
    "gMultDetrendRMSFit",
    "gMedPrcntCVProcSignal"
]

print(
    df[df["ExtractionStatus"] == 1][cols].to_string(index=False)
)

print("\nComparison with ExtractionStatus = 0")

print(
    df.groupby("ExtractionStatus")[
        [
            "gSpatialDetrendRMSFit",
            "gSpatialDetrendRMSFilteredMinusFit",
            "gMultDetrendRMSFit",
            "gMedPrcntCVProcSignal"
        ]
    ].agg(["mean", "median", "min", "max"]).round(4)
)
