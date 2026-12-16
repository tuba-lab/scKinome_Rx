import pandas as pd
from pathlib import Path

folder = Path("results")

files = list(folder.glob("step5_integrated_source_mapping*"))

if not files:
    print("Source mapping file not found in results folder.")

else:
    for file in files:
        print("\nFile:", file.name)

        try:
            if file.suffix.lower() in [".xlsx", ".xls"]:
                df = pd.read_excel(file)
            else:
                df = pd.read_csv(file)

            print("Shape:", df.shape)
            print("\nColumns:")
            print(df.columns.tolist())

            print("\nFirst 10 rows:")
            print(df.head(10).to_string(index=False))

        except Exception as e:
            print("Error:", e)