
import gzip
import csv
import math
from pathlib import Path
from collections import Counter

# --------------------------------------------------
# PATHS
# --------------------------------------------------

PROJECT_DIR = Path(r"C:\Users\SAMSUNG\Desktop\scKinome_Rx")
DATA_FILE = PROJECT_DIR / "data" / "GSE90564_series_matrix.txt.gz"
METADATA_FILE = PROJECT_DIR / "results" / "GSE90564_sample_metadata.csv"
OUTPUT_DIR = PROJECT_DIR / "results"

OUTPUT_DIR.mkdir(exist_ok=True)

print("=" * 70)
print("GSE90564 EXPRESSION MATRIX QC")
print("=" * 70)

# --------------------------------------------------
# LOAD SAMPLE METADATA
# --------------------------------------------------

with open(METADATA_FILE, "r", encoding="utf-8") as f:
    metadata_rows = list(csv.DictReader(f))

metadata_ids = [
    row["GEO_ID"].strip().strip('"')
    for row in metadata_rows
]

# --------------------------------------------------
# READ EXPRESSION TABLE
# --------------------------------------------------

with gzip.open(DATA_FILE, "rt", encoding="utf-8", errors="replace") as f:
    lines = f.readlines()

start_index = None
end_index = None

for i, line in enumerate(lines):
    if line.strip() == "!series_matrix_table_begin":
        start_index = i + 1
    elif line.strip() == "!series_matrix_table_end":
        end_index = i
        break

if start_index is None or end_index is None:
    raise ValueError("Expression table not found.")

table_lines = lines[start_index:end_index]

reader = csv.reader(table_lines, delimiter="\t")

header = next(reader)
header = [h.strip().strip('"') for h in header]

probe_ids = []
sample_stats = {
    sample_id: {
        "values": [],
        "missing": 0,
        "non_numeric": 0
    }
    for sample_id in header[1:]
}

# --------------------------------------------------
# PROCESS EXPRESSION VALUES
# --------------------------------------------------

for row in reader:

    if not row:
        continue

    probe_id = row[0].strip().strip('"')
    probe_ids.append(probe_id)

    for i, sample_id in enumerate(header[1:], start=1):

        if i >= len(row):
            sample_stats[sample_id]["missing"] += 1
            continue

        value = row[i].strip().strip('"')

        if value == "" or value.lower() in ["na", "nan", "null"]:
            sample_stats[sample_id]["missing"] += 1
            continue

        try:
            number = float(value)

            if not math.isfinite(number):
                sample_stats[sample_id]["missing"] += 1
            else:
                sample_stats[sample_id]["values"].append(number)

        except ValueError:
            sample_stats[sample_id]["non_numeric"] += 1

# --------------------------------------------------
# SAMPLE ID CHECK
# --------------------------------------------------

expression_ids = header[1:]

print("\nSAMPLE ID CHECK")
print("-" * 70)

print("Samples in metadata:", len(metadata_ids))
print("Samples in matrix:", len(expression_ids))

print("Same sample IDs:", set(metadata_ids) == set(expression_ids))
print("Same sample order:", metadata_ids == expression_ids)

missing_in_matrix = set(metadata_ids) - set(expression_ids)
extra_in_matrix = set(expression_ids) - set(metadata_ids)

print("Missing from matrix:", missing_in_matrix)
print("Extra in matrix:", extra_in_matrix)

# --------------------------------------------------
# PROBE CHECKS
# --------------------------------------------------

print("\nPROBE CHECK")
print("-" * 70)

print("Total probe rows:", len(probe_ids))
print("Unique probe IDs:", len(set(probe_ids)))
print("Duplicate probe IDs:", len(probe_ids) - len(set(probe_ids)))

# --------------------------------------------------
# SAMPLE EXPRESSION SUMMARY
# --------------------------------------------------

print("\nEXPRESSION VALUE SUMMARY")
print("-" * 70)

qc_results = []

for sample_id, stats in sample_stats.items():

    values = stats["values"]

    if values:

        minimum = min(values)
        maximum = max(values)
        mean_value = sum(values) / len(values)

    else:

        minimum = None
        maximum = None
        mean_value = None

    qc_results.append({
        "Sample_ID": sample_id,
        "Valid_Values": len(values),
        "Missing_Values": stats["missing"],
        "Non_Numeric": stats["non_numeric"],
        "Minimum": minimum,
        "Maximum": maximum,
        "Mean": mean_value
    })

    print(
        f"{sample_id}: "
        f"valid={len(values)}, "
        f"missing={stats['missing']}, "
        f"non_numeric={stats['non_numeric']}, "
        f"min={minimum}, "
        f"max={maximum}, "
        f"mean={mean_value}"
    )

# --------------------------------------------------
# SAVE QC REPORT
# --------------------------------------------------

qc_file = OUTPUT_DIR / "GSE90564_expression_QC.csv"

with open(qc_file, "w", newline="", encoding="utf-8") as f:

    writer = csv.DictWriter(
        f,
        fieldnames=qc_results[0].keys()
    )

    writer.writeheader()
    writer.writerows(qc_results)

print("\n" + "=" * 70)
print("QC REPORT SAVED")
print("=" * 70)

print(qc_file)
print("\nExpression QC completed.")
