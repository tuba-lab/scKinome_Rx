
from pathlib import Path
import pandas as pd

ROOT = Path.cwd()
RESULTS = ROOT / "results"

FILES = [
    "candidate_reproducibility_discovery.csv",
    "candidate_reproducibility_file_inventory.csv",
    "cross_drug_candidate_differences.csv",
    "dataset_eligibility_table.csv",
]

GENES = ["CDK4", "DUSP4", "JUN", "CDK6", "DUSP1", "FOS"]

for filename in FILES:
    path = RESULTS / filename

    print("\n" + "=" * 75)
    print("FILE:", filename)
    print("=" * 75)

    if not path.exists():
        print("File not found; no conclusion can be drawn from this file.")
        continue

    df = pd.read_csv(path)
    print("Shape:", df.shape)
    print("Columns:", df.columns.tolist())

    if "gene" in df.columns:
        subset = df[df["gene"].astype(str).isin(GENES)]
        print("\nFrozen-gene records:")
        print(subset.to_string(index=False))

    else:
        print("\nExisting records:")
        print(df.head(15).to_string(index=False))

print("\nAudit complete. No statistical tests were rerun.")
