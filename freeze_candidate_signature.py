
from pathlib import Path
import pandas as pd
import numpy as np

# ==========================================
# 1. PROJECT PATHS
# ==========================================

ROOT = Path.cwd()
RESULTS = ROOT / "results"

GENE_FILE = RESULTS / "GSE163836_six_gene_three_group_comparison.csv"
CLINICAL_FILE = RESULTS / "scKinome_Rx_final_evidence_matrix.csv"

OUTPUT_FILE = RESULTS / "scKinome_Rx_frozen_candidate_signature.csv"
NOTES_FILE = RESULTS / "scKinome_Rx_signature_freeze_notes.txt"

for path in [GENE_FILE, CLINICAL_FILE]:
    if not path.exists():
        raise FileNotFoundError(f"Required file not found: {path}")

# ==========================================
# 2. DEFINE CANDIDATES BEFORE FURTHER TESTING
# ==========================================

candidates = pd.DataFrame([
    {
        "gene": "CDK4",
        "tier": 1,
        "role": "Exploratory cross-population candidate",
        "expected_direction_FCIBC02PR_vs_FCIBC02": "Down",
        "rationale": "Decreased in both available comparisons against FCIBC02.",
    },
    {
        "gene": "DUSP4",
        "tier": 1,
        "role": "Exploratory cross-population candidate",
        "expected_direction_FCIBC02PR_vs_FCIBC02": "Up",
        "rationale": "Increased in both available comparisons against FCIBC02.",
    },
    {
        "gene": "JUN",
        "tier": 1,
        "role": "Exploratory cross-population candidate",
        "expected_direction_FCIBC02PR_vs_FCIBC02": "Down",
        "rationale": "Decreased in both available comparisons against FCIBC02.",
    },
    {
        "gene": "FOS",
        "tier": 2,
        "role": "Context-specific exploratory candidate",
        "expected_direction_FCIBC02PR_vs_FCIBC02": "Up",
        "rationale": "Strong increase in FCIBC02PR, but slight decrease in SUM149PR.",
    },
    {
        "gene": "DUSP1",
        "tier": 2,
        "role": "Context-specific exploratory candidate",
        "expected_direction_FCIBC02PR_vs_FCIBC02": "Up",
        "rationale": "Increased in FCIBC02PR but nearly unchanged in SUM149PR.",
    },
    {
        "gene": "CDK6",
        "tier": 2,
        "role": "Context-specific exploratory candidate",
        "expected_direction_FCIBC02PR_vs_FCIBC02": "Up",
        "rationale": "Increased in FCIBC02PR but decreased in SUM149PR.",
    },
])

# ==========================================
# 3. LOAD EXISTING RESULTS
# ==========================================

gene_data = pd.read_csv(GENE_FILE)
clinical = pd.read_csv(CLINICAL_FILE)

gene_data["gene"] = gene_data["gene"].astype(str).str.upper()
clinical["gene"] = clinical["gene"].astype(str).str.upper()

# The comparison file contains one row per gene per group.
# Use one representative row per gene because the differences
# are repeated on each group's row.
gene_data = gene_data.drop_duplicates(subset=["gene"]).copy()

# ==========================================
# 4. MERGE EXISTING DISCOVERY EVIDENCE
# ==========================================

columns_to_keep = [
    "gene",
    "FCIBC02PR_minus_FCIBC02",
    "SUM149PR_minus_FCIBC02",
]

gene_data = gene_data[
    [c for c in columns_to_keep if c in gene_data.columns]
]

clinical_columns = [
    "gene",
    "clinical_OR",
    "clinical_raw_p",
    "clinical_adjusted_p",
    "clinical_FDR_significant",
]

clinical = clinical[
    [c for c in clinical_columns if c in clinical.columns]
]

frozen = (
    candidates
    .merge(gene_data, on="gene", how="left", validate="one_to_one")
    .merge(clinical, on="gene", how="left", validate="one_to_one")
)

# ==========================================
# 5. CHECK THE OBSERVED DIRECTIONS
# ==========================================

def direction(value):
    if pd.isna(value):
        return "Unavailable"
    if value > 0:
        return "Up"
    if value < 0:
        return "Down"
    return "No change"

frozen["observed_direction_FCIBC02PR_vs_FCIBC02"] = (
    frozen["FCIBC02PR_minus_FCIBC02"].apply(direction)
)

frozen["observed_direction_SUM149PR_vs_FCIBC02"] = (
    frozen["SUM149PR_minus_FCIBC02"].apply(direction)
)

frozen["FCIBC02PR_direction_matches_plan"] = (
    frozen["observed_direction_FCIBC02PR_vs_FCIBC02"]
    == frozen["expected_direction_FCIBC02PR_vs_FCIBC02"]
)

frozen["clinical_adjusted_significance"] = frozen[
    "clinical_adjusted_p"
].apply(
    lambda p: (
        "Adjusted p < 0.05"
        if pd.notna(p) and p < 0.05
        else "Not adjusted-significant"
        if pd.notna(p)
        else "No clinical result available"
    )
)

# No numerical weights are assigned at this stage.
frozen["signature_weight"] = "Not assigned"

frozen["validation_status"] = (
    "Exploratory candidate; not independently validated"
)

frozen["comparison_caveat"] = (
    "SUM149PR is a different cell line; both differences use "
    "FCIBC02 parental as the reference. Sample and resistance "
    "effects cannot be separated."
)

# ==========================================
# 6. SAVE THE FROZEN CANDIDATE PANEL
# ==========================================

frozen = frozen.sort_values(["tier", "gene"])
frozen.to_csv(OUTPUT_FILE, index=False)

# Save a record of what was frozen and what it means.
notes = """SC KINOME-RX: CANDIDATE SIGNATURE FREEZE

Purpose:
Record a pre-specified exploratory candidate panel before
further clinical evaluation.

Tier 1:
CDK4, DUSP4, JUN.
These show matching descriptive directions in the two
available comparisons against FCIBC02 parental cells.

Tier 2:
FOS, DUSP1, CDK6.
These are retained as context-specific candidates because
their directions or magnitudes are not consistently shared.

Important limitations:
1. GSE163836 has one listed sample per population; independent
   biological replication has not been established.
2. SUM149PR is a different cell line, not a matched parental
   comparator in the current analysis.
3. The Palbociclib treated-versus-control comparison is not
   established resistance-versus-sensitivity evidence.
4. The existing GSE164458 clinical cohort has already been
   examined and is not untouched validation.
5. No numerical gene weights or composite score are assigned.
6. No candidate is claimed to be a validated resistance marker.

Analysis rule:
Do not change the candidate list or expected directions
based on clinical outcome results. If the panel is changed
later, record the reason and version explicitly.
"""

NOTES_FILE.write_text(notes, encoding="utf-8")

print("=" * 60)
print("CANDIDATE PANEL FROZEN")
print("=" * 60)
print("Candidates:", len(frozen))
print("Tier 1:", int((frozen["tier"] == 1).sum()))
print("Tier 2:", int((frozen["tier"] == 2).sum()))
print("\nCandidate directions:")
print(
    frozen[
        [
            "gene",
            "tier",
            "expected_direction_FCIBC02PR_vs_FCIBC02",
            "observed_direction_FCIBC02PR_vs_FCIBC02",
            "observed_direction_SUM149PR_vs_FCIBC02",
            "clinical_adjusted_significance",
        ]
    ].to_string(index=False)
)

print("\nSaved candidate panel:", OUTPUT_FILE)
print("Saved freeze notes:", NOTES_FILE)
print("\nNo weights were assigned and no new statistical tests were run.")
