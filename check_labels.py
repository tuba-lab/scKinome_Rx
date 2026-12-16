
from pathlib import Path
import pandas as pd

results = Path(__file__).resolve().parent / "results"

for name in ["paclitaxel", "palbociclib"]:
    file = results / f"{name}_metadata.csv"

    print("\n" + "=" * 50)
    print(name.upper())
    print("=" * 50)

    df = pd.read_csv(file, index_col=0)

    print("\nColumns:")
    print(df.columns.tolist())

    for col in ["response", "drug", "cell_type", "batch"]:
        if col in df.columns:
            print(f"\n{col} counts:")
            print(df[col].value_counts(dropna=False))

    if "drug" in df.columns and "response" in df.columns:
        print("\nDrug by response:")
        print(pd.crosstab(df["drug"], df["response"], dropna=False))

    if "cell_type" in df.columns and "response" in df.columns:
        print("\nCell line by response:")
        print(pd.crosstab(
            df["cell_type"], df["response"], dropna=False
        ))

print("\nLabel inspection complete.")
