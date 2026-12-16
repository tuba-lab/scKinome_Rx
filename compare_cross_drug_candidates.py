
from pathlib import Path
import pandas as pd

PROJECT_DIR = Path.cwd()
RESULTS_DIR = PROJECT_DIR / "results"

# Existing results from earlier analyses
paclitaxel_file = (
    RESULTS_DIR / "paclitaxel_candidate_comparison.csv"
)

palbociclib_file = (
    RESULTS_DIR / "palbociclib_candidate_expression.csv"
)

output_file = (
    RESULTS_DIR / "cross_drug_candidate_comparison.csv"
)

for file in [paclitaxel_file, palbociclib_file]:
    if not file.exists():
        raise FileNotFoundError(f"Missing file: {file}")

# Load existing results
tax = pd.read_csv(paclitaxel_file)
pal = pd.read_csv(palbociclib_file)

print("Paclitaxel columns:", list(tax.columns))
print("Palbociclib columns:", list(pal.columns))

# Standardize gene names
tax["gene"] = tax["gene"].astype(str).str.upper()
pal["gene"] = pal["gene"].astype(str).str.upper()

# Paclitaxel comparison: resistant minus parental
tax = tax[
    ["gene", "mean_difference"]
].rename(columns={
    "mean_difference": "paclitaxel_difference"
})

# Palbociclib data contain group means rather than a
# precomputed resistance-versus-control comparison.
# Identify the group names before calculating a contrast.
print("\nPalbociclib groups:")
print(pal["group"].value_counts(dropna=False))

print("\nExample Palbociclib rows:")
print(pal.head(10).to_string(index=False))

# Save Paclitaxel results with the available Palbociclib
# rows for transparent inspection; do not infer a contrast
# until the group labels and their meaning are confirmed.
merged = tax.merge(
    pal,
    on="gene",
    how="outer",
    validate="one_to_many"
)

merged.to_csv(output_file, index=False)

print("\nSaved combined candidate table:")
print(output_file)

print(
    "\nInterpretation warning: this file combines existing "
    "results; it is not independent validation. The Palbociclib "
    "treated-versus-control contrast must be defined from "
    "verified group labels, and shared control cells must be "
    "accounted for."
)
