import pandas as pd

# Correct file location
file_path = "results/paclitaxel_cell_metadata.csv"

df = pd.read_csv(file_path)

print("Dataset shape:", df.shape)

print("\nAvailable columns:")
print(df.columns.tolist())

print("\nFirst five rows:")
print(df.head())