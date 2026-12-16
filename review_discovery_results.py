
import pandas as pd
from pathlib import Path

results = Path("results")

files = [
    "kinase_expression_comparison.csv",
    "candidate_detection_summary.csv",
    "candidate_kinase_genes.csv",
    "fcibc02_sample_label_audit.csv",
]

for filename in files:
    path = results / filename
    print("\n" + "=" * 60)
    print(filename)
    print("=" * 60)

    if not path.exists():
        print("File not found.")
        continue

    df = pd.read_csv(path)
    print("Shape:", df.shape)
    print("Columns:", df.columns.tolist())
    print(df.to_string(index=False))
