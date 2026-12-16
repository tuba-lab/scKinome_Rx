
from pathlib import Path
import pandas as pd

file_path = Path("data/GSE164458_BrighTNess_RNAseq_log2_Processed_ASTOR.txt")

print("File exists:", file_path.exists())
print("File size (MB):", round(file_path.stat().st_size / (1024 * 1024), 2))

# Read only the first five rows and columns for initial inspection
df = pd.read_csv(file_path, sep="\t", nrows=5, low_memory=False)

print("\nMatrix shape (first 5 rows only):", df.shape)
print("\nColumn names:")
print(df.columns[:15].tolist())

print("\nFirst five rows:")
print(df.iloc[:, :8].to_string(index=False))
