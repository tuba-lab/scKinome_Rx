
from pathlib import Path
import pandas as pd

BASE_DIR = Path(__file__).resolve().parents[2]

RESULTS_DIR = BASE_DIR / "results" / "GSE86839_limma"

files = [
    "acquired_vs_naive.csv",
    "residual_vs_naive.csv",
    "mitochondrial_probe_gene_mapping.csv",
]

print("\n========== ORIGINAL LIMMA FILE AUDIT ==========\n")

for filename in files:

    filepath = RESULTS_DIR / filename

    print("\n" + "=" * 65)
    print("FILE:", filename)
    print("=" * 65)

    if not filepath.exists():
        print("FILE NOT FOUND:", filepath)
        continue

    df = pd.read_csv(filepath)

    print("Rows:", len(df))
    print("Columns:", list(df.columns))

    print("\nFirst five rows:")
    print(df.head().to_string(index=False))

    # Check columns that may contain gene symbols
    symbol_columns = [
        col for col in df.columns
        if any(word in col.lower() for word in
               ["symbol", "gene_name", "genesymbol"])
    ]

    for col in symbol_columns:

        symbols = (
            df[col]
            .dropna()
            .astype(str)
            .str.strip()
        )

        symbols = symbols[symbols != ""]

        print(f"\nSymbol column: {col}")
        print("Non-empty entries:", len(symbols))
        print("Unique entries:", symbols.nunique())
        print("Duplicate entries:", len(symbols) - symbols.nunique())

print("\n========== AUDIT FINISHED ==========\n")
