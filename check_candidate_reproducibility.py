
from pathlib import Path
import pandas as pd

PROJECT_DIR = Path.cwd()
RESULTS_DIR = PROJECT_DIR / "results"

# Candidate genes from our preliminary analysis
candidates = [
    "FOS", "DUSP1", "DUSP4", "DUSP6",
    "CDK6", "CCNE1", "E2F2", "CCNA2",
    "CDK2", "CDK4", "MAPK1", "MAPK3",
    "MAPK14", "CDKN1A", "CDKN1B"
]

# Existing gene-level comparison
discovery_file = (
    RESULTS_DIR / "MAPK_CellCycle_gene_comparison.csv"
)

if not discovery_file.exists():
    raise FileNotFoundError(
        f"Cannot find discovery results: {discovery_file}"
    )

discovery = pd.read_csv(discovery_file)

discovery = discovery[
    discovery["gene"].isin(candidates)
].copy()

discovery["dataset"] = "GSE163836"
discovery["comparison"] = "FCIBC02PR_vs_FCIBC02"
discovery["evidence_type"] = "Exploratory cell-level expression"

# These files are already present from earlier project analyses.
# They are inspected only if they exist; no new evidence is invented.
possible_files = [
    RESULTS_DIR / "paclitaxel_candidate_comparison.csv",
    RESULTS_DIR / "palbociclib_candidate_expression.csv",
    RESULTS_DIR / "candidate_detection_summary.csv",
]

other_files = []

for file in possible_files:
    if file.exists():
        try:
            table = pd.read_csv(file)
            print(f"\nFound: {file.name}")
            print("Columns:", list(table.columns))
            print("Rows:", len(table))
            other_files.append({
                "file": file.name,
                "rows": len(table),
                "columns": ", ".join(table.columns)
            })
        except Exception as error:
            print(f"Could not read {file.name}: {error}")

# Save a clean candidate list from the discovery comparison.
discovery_output = (
    RESULTS_DIR / "candidate_reproducibility_discovery.csv"
)

discovery.to_csv(discovery_output, index=False)

# Save an inventory of other available results.
inventory_output = (
    RESULTS_DIR / "candidate_reproducibility_file_inventory.csv"
)

pd.DataFrame(other_files).to_csv(inventory_output, index=False)

print("\n" + "=" * 55)
print("CANDIDATE REPRODUCIBILITY AUDIT — INITIAL STEP")
print("=" * 55)

print("\nDiscovery candidates:")
print(
    discovery[
        [
            "gene",
            "program",
            "mean_difference_resistant_minus_parental"
        ]
    ].to_string(index=False)
)

print("\nSaved discovery candidates to:")
print(discovery_output)

print("\nSaved existing-file inventory to:")
print(inventory_output)

print(
    "\nImportant: this script inventories previous results. "
    "It does not establish independent reproducibility, "
    "cross-drug validation, or statistical significance."
)
