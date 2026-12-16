
from pathlib import Path
import pandas as pd

ROOT = Path.cwd()
DATA = ROOT / "data"
RESULTS = ROOT / "results"

FILES = [
    RESULTS / "GSE131984_annotation_audit_reviewed.csv",
    RESULTS / "GSE131984_source_annotation_audit.csv",
    RESULTS / "GSE131984_condition_counts.csv",
    RESULTS / "GSE131984_matched_metadata.csv",
]

for path in FILES:
    print("\n" + "=" * 75)
    print(path.name)
    print("=" * 75)

    if not path.exists():
        print("FILE NOT FOUND")
        continue

    df = pd.read_csv(path)

    print("Shape:", df.shape)
    print("Columns:", df.columns.tolist())
    print(df.head(20).to_string(index=False))

print("\nInspection complete. No data were modified.")
