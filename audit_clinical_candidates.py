
from pathlib import Path
import pandas as pd

PROJECT_DIR = Path.cwd()
RESULTS_DIR = PROJECT_DIR / "results"

# Existing clinical analysis files
evidence_file = RESULTS_DIR / "scKinome_Rx_evidence_table.csv"
expression_file = (
    RESULTS_DIR / "GSE164458_candidate_expression_with_metadata.csv"
)

candidates = [
    "AKT2", "AKT3", "CDK12", "CDK16", "CDK18",
    "CDK19", "CDK4", "CDK6", "CDK9", "MAPK13",
    "MAPK15", "MTOR", "PIK3CA", "PIK3R3"
]

# -------------------------------------------
# 1. Check available files
# -------------------------------------------

for file in [evidence_file, expression_file]:
    if not file.exists():
        raise FileNotFoundError(
            f"Required file not found: {file}"
        )

# -------------------------------------------
# 2. Load existing clinical evidence
# -------------------------------------------

evidence = pd.read_csv(evidence_file)

print("Evidence table columns:")
print(list(evidence.columns))

print("\nEvidence table shape:", evidence.shape)

# Find the gene column
gene_col = next(
    (
        col for col in evidence.columns
        if col.lower() in ["gene", "gene_symbol", "symbol"]
    ),
    None
)

if gene_col is None:
    raise ValueError(
        "Could not identify the gene column in the evidence table."
    )

evidence[gene_col] = evidence[gene_col].astype(str).str.upper()

selected = evidence[
    evidence[gene_col].isin(candidates)
].copy()

# -------------------------------------------
# 3. Display relevant evidence
# -------------------------------------------

print("\n" + "=" * 60)
print("EXISTING CLINICAL EVIDENCE FOR CANDIDATE GENES")
print("=" * 60)

if selected.empty:
    print("No matching candidates were found in the evidence table.")
else:
    print(selected.to_string(index=False))

# -------------------------------------------
# 4. Inspect clinical expression metadata
# -------------------------------------------

clinical = pd.read_csv(expression_file)

print("\n" + "=" * 60)
print("CLINICAL EXPRESSION FILE AUDIT")
print("=" * 60)

print("Rows:", len(clinical))
print("Columns:", list(clinical.columns))

# Save the candidate-specific evidence audit
output_file = RESULTS_DIR / "clinical_candidate_evidence_audit.csv"
selected.to_csv(output_file, index=False)

print("\nAudit saved to:")
print(output_file)

print(
    "\nThis script inspects existing results only. "
    "It does not perform a new clinical validation or "
    "establish that any candidate predicts treatment response."
)
