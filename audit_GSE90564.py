
import gzip
import csv
import re
from pathlib import Path
from collections import Counter

# --------------------------------------------------
# PATHS
# --------------------------------------------------

PROJECT_DIR = Path(r"C:\Users\SAMSUNG\Desktop\scKinome_Rx")
DATA_FILE = PROJECT_DIR / "data" / "GSE90564_series_matrix.txt.gz"
OUTPUT_DIR = PROJECT_DIR / "results"

OUTPUT_DIR.mkdir(exist_ok=True)

# --------------------------------------------------
# READ GEO SERIES MATRIX
# --------------------------------------------------

with gzip.open(DATA_FILE, "rt", encoding="utf-8", errors="replace") as f:
    lines = f.readlines()

metadata = {}

for line in lines:
    if line.startswith("!Sample_"):
        row = line.rstrip("\n").split("\t")
        key = row[0].replace("!Sample_", "")
        metadata[key] = row[1:]

sample_count = len(metadata["geo_accession"])

print("=" * 70)
print("GSE90564 SAMPLE METADATA QC")
print("=" * 70)

print(f"Total samples: {sample_count}")

# --------------------------------------------------
# EXTRACT SAMPLE INFORMATION
# --------------------------------------------------

samples = []

for i in range(sample_count):

    sample_id = metadata["geo_accession"][i]
    title = metadata.get("title", [""] * sample_count)[i]
    source = metadata.get("source_name_ch1", [""] * sample_count)[i]
    characteristics = metadata.get("characteristics_ch1", [""] * sample_count)[i]

    combined_text = f"{title} {source} {characteristics}".lower()

    # Identify cell line
    cell_lines = [
        "BT20",
        "SUM149",
        "MDA-MB-231",
        "MDA-MB-436",
        "MDA-MB-468"
    ]

    cell_line = None

    for line_name in cell_lines:
        if line_name.lower() in combined_text:
            cell_line = line_name
            break

    # Identify group
    if "parental" in combined_text:
        group = "Parental"
    elif "resistant" in combined_text:
        group = "Resistant"
    else:
        group = "Unknown"

    # Extract replicate number from title
    match = re.search(r"\b(\d+)\b", title)

    replicate = match.group(1) if match else "Unknown"

    samples.append({
        "GEO_ID": sample_id,
        "Title": title,
        "Cell_Line": cell_line,
        "Group": group,
        "Replicate": replicate,
        "Source": source,
        "Characteristics": characteristics
    })

# --------------------------------------------------
# SAVE METADATA CSV
# --------------------------------------------------

metadata_file = OUTPUT_DIR / "GSE90564_sample_metadata.csv"

with open(metadata_file, "w", newline="", encoding="utf-8") as f:

    writer = csv.DictWriter(
        f,
        fieldnames=samples[0].keys()
    )

    writer.writeheader()
    writer.writerows(samples)

print(f"\nMetadata saved to:")
print(metadata_file)

# --------------------------------------------------
# QC CHECKS
# --------------------------------------------------

print("\n" + "=" * 70)
print("SAMPLE COUNTS BY CELL LINE AND GROUP")
print("=" * 70)

counts = Counter(
    (sample["Cell_Line"], sample["Group"])
    for sample in samples
)

cell_lines = sorted(set(sample["Cell_Line"] for sample in samples))

for cell_line in cell_lines:

    parental = counts[(cell_line, "Parental")]
    resistant = counts[(cell_line, "Resistant")]

    print(
        f"{cell_line:15s} "
        f"Parental: {parental} | "
        f"Resistant: {resistant} | "
        f"Total: {parental + resistant}"
    )

# --------------------------------------------------
# QC WARNINGS
# --------------------------------------------------

print("\n" + "=" * 70)
print("QC WARNINGS")
print("=" * 70)

unknown_samples = [
    s for s in samples
    if s["Cell_Line"] is None or s["Group"] == "Unknown"
]

if unknown_samples:
    print("WARNING: Samples with missing classifications:")
    for s in unknown_samples:
        print(s["GEO_ID"], s["Title"])
else:
    print("All samples have assigned cell lines and groups.")

print("\nTotal parental samples:",
      sum(s["Group"] == "Parental" for s in samples))

print("Total resistant samples:",
      sum(s["Group"] == "Resistant" for s in samples))

print("\nMetadata QC completed.")
