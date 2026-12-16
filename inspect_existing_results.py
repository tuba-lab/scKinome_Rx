
from pathlib import Path
import pandas as pd

results_folder = Path("results")

files = [
    "candidate_reproducibility_discovery.csv",
    "cross_drug_candidate_comparison.csv",
    "cross_drug_candidate_differences.csv",
    "dataset_eligibility_table.csv",
]

for filename in files:
    filepath = results_folder / filename

    print("\n" + "=" * 70)
    print(f"FILE: {filename}")
    print("=" * 70)

    if not filepath.exists():
        print("FILE NOT FOUND")
        continue

    try:
        df = pd.read_csv(filepath)

        print("Shape:", df.shape)
        print("Columns:", df.columns.tolist())
        print("\nFirst 12 rows:")
        print(df.head(12).to_string(index=False))

    except Exception as error:
        print("Could not read file:", error)
