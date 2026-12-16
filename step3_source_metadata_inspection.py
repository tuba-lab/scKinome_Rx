
from pathlib import Path
import pandas as pd

PROJECT = Path(r"C:\Users\SAMSUNG\Desktop\scKinome_Rx")

folders = [
    PROJECT / "data",
    PROJECT / "results"
]

keywords = ["GSE163836", "GSE131984"]

print("\n========== SOURCE FILE INVENTORY ==========")

for folder in folders:
    print(f"\nFOLDER: {folder}")

    for file in folder.iterdir():
        if any(k.lower() in file.name.lower() for k in keywords):
            print(file.name)

print("\n========== EXISTING METADATA INSPECTION ==========")

results = PROJECT / "results"

for name in [
    "GSE131984_matched_metadata.csv",
    "GSE131984_metadata_audit.csv",
    "GSE163836_six_gene_three_group_comparison.csv",
    "original_sample_group_mapping.csv",
    "fcibc02_sample_label_audit.csv",
    "sum159_condition_label_audit.csv"
]:

    path = results / name

    if path.exists():
        print("\n" + "=" * 55)
        print("FILE:", name)

        try:
            df = pd.read_csv(path)

            print("Shape:", df.shape)
            print("Columns:", df.columns.tolist())
            print(df.head(10).to_string(index=False))

        except Exception as e:
            print("Could not read:", e)

print("\n========== INSPECTION FINISHED ==========")
