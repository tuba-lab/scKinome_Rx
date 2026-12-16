import gzip

file_path = "data/GSE90564_series_matrix.txt.gz"

print("=" * 70)
print("GSE90564 — GEO PROCESSING INFORMATION")
print("=" * 70)

with gzip.open(file_path, "rt", encoding="utf-8", errors="replace") as f:
    lines = f.readlines()

# Find processing-related information
keywords = [
    "normaliz",
    "log transform",
    "processed data",
    "data processing",
    "platform",
    "expression values",
]

print("\n--- PROCESSING INFORMATION ---")

for line in lines:
    if line.startswith("!"):
        if any(keyword in line.lower() for keyword in keywords):
            print(line.strip())

# Find the expression matrix
print("\n--- MATRIX HEADER ---")

matrix_start = None

for i, line in enumerate(lines):
    if "!series_matrix_table_begin" in line:
        matrix_start = i
        break

if matrix_start is not None:
    for line in lines[matrix_start:matrix_start + 6]:
        print(line.strip())
else:
    print("Expression matrix section not found.")