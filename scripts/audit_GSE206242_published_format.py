
import pandas as pd
import numpy as np
import gzip
from pathlib import Path

# ==================================================
# 1. PROJECT PATHS
# ==================================================

BASE_DIR = Path(__file__).resolve().parents[2]

input_file = (
    BASE_DIR / "data" / "GSE206242_analyzed_data.txt.gz"
)

output_file = (
    BASE_DIR / "results" / "GSE206242_format_audit.csv"
)

# ==================================================
# 2. READ ORIGINAL PUBLISHED FILE
# ==================================================

print("Reading original GEO published results...")

with gzip.open(input_file, "rt", encoding="utf-8") as f:
    df = pd.read_csv(f, sep="\t", dtype=str)

print("Original dimensions:", df.shape)
print("Original columns:", df.columns.tolist())

# Rename first column
df = df.rename(columns={"Unnamed: 0": "Gene"})

# ==================================================
# 3. RECONSTRUCT MALFORMED NUMBERS FOR AUDITING
# ==================================================

def repair_number(value):

    if pd.isna(value) or str(value).strip() in ["NA", ""]:
        return np.nan

    value = str(value).strip()

    # Remove extra periods while retaining the first decimal point.
    if value.count(".") > 1:

        parts = value.split(".")

        value = parts[0] + "." + "".join(parts[1:])

    return pd.to_numeric(value, errors="coerce")


numeric_columns = [
    "baseMean",
    "log2FoldChange",
    "lfcSE",
    "stat",
    "pvalue",
    "padj"
]

for column in numeric_columns:

    df[column + "_reconstructed"] = (
        df[column].apply(repair_number)
    )

print("\nNumeric reconstruction completed.")

# ==================================================
# 4. CHECK STATISTICAL RELATIONSHIP
# ==================================================

lfc = df["log2FoldChange_reconstructed"]
se = df["lfcSE_reconstructed"]
stat = df["stat_reconstructed"]

valid = (
    lfc.notna()
    & se.notna()
    & stat.notna()
    & (se != 0)
)

calculated_stat = lfc[valid] / se[valid]

observed_stat = stat[valid]

absolute_difference = np.abs(
    calculated_stat - observed_stat
)

# ==================================================
# 5. CREATE AUDIT TABLE
# ==================================================

audit = pd.DataFrame({

    "Gene": df.loc[valid, "Gene"].values,

    "Reconstructed_LFC": lfc[valid].values,

    "Reconstructed_SE": se[valid].values,

    "Reconstructed_Stat": observed_stat.values,

    "Calculated_Stat": calculated_stat.values,

    "Absolute_Difference": absolute_difference.values

})

audit["Stat_Agreement"] = (
    audit["Absolute_Difference"] < 0.001
)

# ==================================================
# 6. PRINT AUDIT SUMMARY
# ==================================================

total_valid = len(audit)

matching = audit["Stat_Agreement"].sum()

mismatching = total_valid - matching

agreement_percentage = (
    matching / total_valid * 100
    if total_valid > 0 else 0
)

print("\n==========================================")
print("GSE206242 PUBLISHED FORMAT AUDIT")
print("==========================================")

print("Total genes:", len(df))

print("Rows with valid statistical values:", total_valid)

print("Rows agreeing within 0.001:", matching)

print("Rows not agreeing:", mismatching)

print(
    "Agreement percentage:",
    round(agreement_percentage, 2),
    "%"
)

# ==================================================
# 7. INSPECT FIRST 15 MATCHING ROWS
# ==================================================

print("\nFIRST 15 MATCHING ROWS")

print(
    audit[audit["Stat_Agreement"]]
    .head(15)
    .to_string(index=False)
)

# ==================================================
# 8. INSPECT FIRST 15 MISMATCHED ROWS
# ==================================================

mismatches = audit[
    ~audit["Stat_Agreement"]
].copy()

print("\n==========================================")
print("FIRST 15 MISMATCHED GENES")
print("==========================================")

print(
    mismatches.head(15).to_string(index=False)
)

print("\nTotal mismatched rows:", len(mismatches))

# ==================================================
# 9. SAVE AUDIT REPORT
# ==================================================

output_file.parent.mkdir(
    parents=True,
    exist_ok=True
)

audit.to_csv(output_file, index=False)

print("\n==========================================")
print("AUDIT REPORT SAVED")
print("==========================================")

print(output_file)

print("\nOriginal published file remains unchanged.")
