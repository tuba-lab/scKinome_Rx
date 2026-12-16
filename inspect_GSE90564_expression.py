
import gzip
from pathlib import Path

PROJECT_DIR = Path(r"C:\Users\SAMSUNG\Desktop\scKinome_Rx")

DATA_FILE = PROJECT_DIR / "data" / "GSE90564_series_matrix.txt.gz"

print("=" * 70)
print("GSE90564 EXPRESSION DATA STRUCTURE INSPECTION")
print("=" * 70)

with gzip.open(DATA_FILE, "rt", encoding="utf-8", errors="replace") as f:
    lines = f.readlines()

# Locate the expression table
start_index = None
end_index = None

for i, line in enumerate(lines):
    if line.strip() == "!series_matrix_table_begin":
        start_index = i + 1

    elif line.strip() == "!series_matrix_table_end":
        end_index = i
        break

if start_index is None or end_index is None:
    print("\nNo expression table found in the Series Matrix.")
    print("We may need to download supplementary expression files.")
else:
    table_lines = lines[start_index:end_index]

    print("\nExpression table detected!")

    # Header
    header = table_lines[0].strip().split("\t")

    print("\nNumber of columns:", len(header))
    print("Number of sample columns:", len(header) - 1)

    print("\nFirst column name:")
    print(header[0])

    print("\nSample columns:")
    print(len(header[1:]))

    # Count expression rows without reading expression values
    expression_rows = table_lines[1:]

    print("\nNumber of expression rows:", len(expression_rows))

    print("\nFirst 5 column names:")
    for col in header[:5]:
        print(col)

    print("\nLast 5 sample IDs:")
    for col in header[-5:]:
        print(col)

    print("\nStructure inspection completed.")
