
import pandas as pd

file_path = "data/GPL13607_platform_full.txt"

# Find the beginning of the platform table
with open(file_path, "r", encoding="utf-8", errors="replace") as f:
    lines = f.readlines()

start = next(
    i for i, line in enumerate(lines)
    if line.strip() == "!platform_table_begin"
)

print("\nPLATFORM TABLE HEADER")
print("=" * 65)

header = lines[start + 1].strip().split("\t")
print(header)

print("\nFIRST FIVE PLATFORM RECORDS")
print("=" * 65)

for line in lines[start + 2:start + 7]:
    print(line.strip())

print("\nPLATFORM TABLE SUMMARY")
print("=" * 65)

end = next(
    i for i, line in enumerate(lines[start + 1:], start + 1)
    if line.strip() == "!platform_table_end"
)

table = pd.read_csv(
    file_path,
    sep="\t",
    skiprows=start + 1,
    nrows=end - start - 2,
    dtype=str
)

print("Total platform records:", len(table))
print("Number of columns:", len(table.columns))
print("Column names:", table.columns.tolist())

print("\nFirst five rows:")
print(table.head().to_string(index=False))
