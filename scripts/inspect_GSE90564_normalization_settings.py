
import gzip
from pathlib import Path

data_dir = Path("data/GSE90564_RAW")

sample_file = next(
    data_dir.glob("GSM2406860*.txt.gz")
)

keywords = [
    "normal",
    "dye",
    "scale",
    "median",
    "spatial",
    "background",
    "signal",
    "algorithm",
    "protocol"
]

print("Inspecting:", sample_file.name)

with gzip.open(sample_file, "rt", errors="replace") as f:
    lines = f.readlines()

print("\nMatching Agilent processing parameter lines:\n")

for i, line in enumerate(lines):
    lower = line.lower()

    if any(keyword in lower for keyword in keywords):
        print(f"Line {i + 1}: {line.strip()}")

print("\nInspection completed.")
