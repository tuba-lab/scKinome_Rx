
from pathlib import Path
import pandas as pd

PROJECT = Path(r"C:\Users\SAMSUNG\Desktop\scKinome_Rx")
DATA = PROJECT / "data"
RESULTS = PROJECT / "results"

RESULTS.mkdir(exist_ok=True)

files = [
    "GSE131984_scRNA_metadata.txt",
    "GSE163836_cell_metadata.csv",
    "GSE163836_cell_groups.txt",
    "GSE163836_cell_ids.txt"
]

for filename in files:

    path = DATA / filename

    print("\n" + "=" * 65)
    print("FILE:", filename)
    print("=" * 65)

    if not path.exists():
        print("FILE NOT FOUND")
        continue

    try:

        if filename.endswith(".csv"):
            df = pd.read_csv(path)

        elif filename.endswith(".txt"):
            df = pd.read_csv(
                path,
                sep=None,
                engine="python"
            )

        print("Shape:", df.shape)
        print("Columns:", df.columns.tolist())

        print("\nFirst 10 rows:")
        print(df.head(10).to_string())

        print("\nUnique values per column:")

        for col in df.columns:

            print("\nCOLUMN:", col)
            print("Unique:", df[col].nunique(dropna=True))

            if df[col].nunique(dropna=True) <= 30:
                print(df[col].value_counts(dropna=False))

        output = RESULTS / (
            filename.replace(".txt", "").replace(".csv", "")
            + "_full_inspection.csv"
        )

        df.to_csv(output, index=False)

    except Exception as e:
        print("Inspection error:", e)

print("\n" + "=" * 65)
print("ORIGINAL ANNOTATION INSPECTION FINISHED")
print("Results:", RESULTS)
