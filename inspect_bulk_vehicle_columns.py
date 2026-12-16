import pandas as pd

file_path = "data/GSE163361_Cuff_Gene_Counts.csv.gz"

# Read only the column names
df = pd.read_csv(file_path, compression="gzip", nrows=0)

print("\nFCIBC02 PARENTAL VEHICLE COLUMNS:")
for col in df.columns:
    if "FC-IBC02_Parental" in col and "Vehicle" in col:
        print(col)

print("\nFCIBC02 RESISTANT VEHICLE COLUMNS:")
for col in df.columns:
    if "FC-IBC02_Paclitaxel_resistant" in col and "Vehicle" in col:
        print(col)