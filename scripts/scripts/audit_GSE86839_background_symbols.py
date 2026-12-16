
from pathlib import Path
import pandas as pd
import re

BASE_DIR = Path(__file__).resolve().parents[2]

RESULTS_DIR = BASE_DIR / "results" / "GSE86839_limma"
PATHWAY_DIR = RESULTS_DIR / "pathway_enrichment"

acquired = pd.read_csv(RESULTS_DIR / "acquired_vs_naive.csv")
residual = pd.read_csv(RESULTS_DIR / "residual_vs_naive.csv")
background_df = pd.read_csv(PATHWAY_DIR / "background_genes.csv")

def get_symbols(df):
    return (
        df["GeneSymbol"]
        .dropna()
        .astype(str)
        .str.strip()
    )

acquired_symbols = get_symbols(acquired)
residual_symbols = get_symbols(residual)
background_symbols = set(
    background_df["GeneSymbol"].dropna().astype(str).str.strip()
)

acquired_unique = set(acquired_symbols)
residual_unique = set(residual_symbols)

print("\n========== BACKGROUND SYMBOL AUDIT ==========\n")

print("Unique acquired symbols:", len(acquired_unique))
print("Unique residual symbols:", len(residual_unique))
print("Existing background symbols:", len(background_symbols))

print("\nDo acquired and residual symbol sets match?")
print(acquired_unique == residual_unique)

print("\nAcquired symbols absent from background:",
      len(acquired_unique - background_symbols))

print("Residual symbols absent from background:",
      len(residual_unique - background_symbols))

print("\nBackground symbols absent from original annotations:",
      len(background_symbols - acquired_unique))

missing = sorted(acquired_unique - background_symbols)

print("\n========== EXAMPLES OF SYMBOLS ABSENT FROM BACKGROUND ==========")
print("First 50:")
print(missing[:50])

# Check unusual annotation formats
print("\n========== SYMBOL FORMAT CHECK ==========\n")

patterns = {
    "Contains ///": r"///",
    "Contains comma": r",",
    "Contains semicolon": r";",
    "Contains vertical bar": r"\|",
    "Contains slash": r"/",
    "Contains whitespace inside symbol": r"\s",
    "Contains parentheses": r"[()]",
}

for label, pattern in patterns.items():
    matches = [
        symbol for symbol in acquired_unique
        if re.search(pattern, symbol)
    ]

    print(f"{label}: {len(matches)}")

    if matches:
        print("Examples:", sorted(matches)[:15])

# Check whether the existing background is a subset
print("\n========== BACKGROUND SUBSET CHECK ==========\n")

print(
    "All background symbols occur in acquired annotations:",
    background_symbols.issubset(acquired_unique)
)

print(
    "All background symbols occur in residual annotations:",
    background_symbols.issubset(residual_unique)
)

print("\n========== AUDIT COMPLETE ==========\n")
