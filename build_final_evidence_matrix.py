
from pathlib import Path
import pandas as pd

# ==========================================
# 1. PROJECT PATHS
# ==========================================

PROJECT_DIR = Path.cwd()
RESULTS_DIR = PROJECT_DIR / "results"

OUTPUT_FILE = RESULTS_DIR / "scKinome_Rx_final_evidence_matrix.csv"

# ==========================================
# 2. INPUT FILES
# ==========================================

files = {
    "paclitaxel": RESULTS_DIR / "paclitaxel_candidate_comparison.csv",
    "palbociclib": RESULTS_DIR / "palbociclib_candidate_expression.csv",
    "clinical": RESULTS_DIR / "scKinome_Rx_evidence_table.csv",
    "gene_comparison": RESULTS_DIR / "MAPK_CellCycle_gene_comparison.csv",
    "cross_drug": RESULTS_DIR / "cross_drug_candidate_differences.csv",
}

for name, file in files.items():
    if not file.exists():
        raise FileNotFoundError(
            f"Missing {name} input file:\n{file}"
        )

# ==========================================
# 3. LOAD EXISTING RESULTS
# ==========================================

tax = pd.read_csv(files["paclitaxel"])
pal = pd.read_csv(files["palbociclib"])
clinical = pd.read_csv(files["clinical"])
gene_comparison = pd.read_csv(files["gene_comparison"])
cross_drug = pd.read_csv(files["cross_drug"])

for df in [tax, pal, clinical, gene_comparison, cross_drug]:
    if "gene" in df.columns:
        df["gene"] = df["gene"].astype(str).str.upper()

# ==========================================
# 4. PREPARE PACLITAXEL RESULTS
# ==========================================

tax = tax.rename(columns={
    "parental_mean": "tax_parental_mean",
    "resistant_mean": "tax_resistant_mean",
    "mean_difference": "tax_resistant_minus_parental",
    "parental_detection": "tax_parental_detection",
    "resistant_detection": "tax_resistant_detection",
    "detection_difference": "tax_detection_difference",
})

tax_columns = [
    "gene",
    "tax_parental_mean",
    "tax_resistant_mean",
    "tax_resistant_minus_parental",
    "tax_parental_detection",
    "tax_resistant_detection",
    "tax_detection_difference",
]
tax = tax[[c for c in tax_columns if c in tax.columns]]

# ==========================================
# 5. PREPARE PALBOCICLIB RESULTS
# ==========================================

# Use the two verified main groups only.
pal_main = pal[pal["group"].isin(["control", "Pal"])].copy()

pal_wide = pal_main.pivot(
    index="gene",
    columns="group",
    values="mean_expression"
).reset_index()

pal_wide = pal_wide.rename(columns={
    "control": "pal_control_mean",
    "Pal": "pal_treated_mean",
})

if {"pal_control_mean", "pal_treated_mean"}.issubset(
    pal_wide.columns
):
    pal_wide["pal_treated_minus_control"] = (
        pal_wide["pal_treated_mean"]
        - pal_wide["pal_control_mean"]
    )

# ==========================================
# 6. PREPARE CLINICAL EVIDENCE
# ==========================================

clinical_columns = [
    "gene",
    "n_patients",
    "odds_ratio_per_expression_unit",
    "OR_CI_lower",
    "OR_CI_upper",
    "p_value",
    "adjusted_p_value",
    "clinical_FDR_significant",
    "discovery_direction",
    "interpretation",
]

clinical = clinical[
    [c for c in clinical_columns if c in clinical.columns]
].copy()

clinical = clinical.rename(columns={
    "n_patients": "clinical_n_patients",
    "odds_ratio_per_expression_unit": "clinical_OR",
    "OR_CI_lower": "clinical_OR_CI_lower",
    "OR_CI_upper": "clinical_OR_CI_upper",
    "p_value": "clinical_raw_p",
    "adjusted_p_value": "clinical_adjusted_p",
})

# ==========================================
# 7. PREPARE GENE-LEVEL DISCOVERY RESULTS
# ==========================================

gene_columns = [
    "gene",
    "program",
    "parental_mean_expression",
    "resistant_mean_expression",
    "mean_difference_resistant_minus_parental",
    "parental_detection_fraction",
    "resistant_detection_fraction",
]

gene_comparison = gene_comparison[
    [c for c in gene_columns if c in gene_comparison.columns]
].copy()

gene_comparison = gene_comparison.rename(columns={
    "program": "discovery_program",
    "parental_mean_expression": "program_parental_mean",
    "resistant_mean_expression": "program_resistant_mean",
    "mean_difference_resistant_minus_parental":
        "program_resistant_minus_parental",
})

# ==========================================
# 8. MERGE THE EXISTING RESULTS
# ==========================================

evidence = (
    tax
    .merge(pal_wide, on="gene", how="outer")
    .merge(clinical, on="gene", how="outer")
    .merge(gene_comparison, on="gene", how="outer")
)

# ==========================================
# 9. ADD EVIDENCE AND LIMITATION NOTES
# ==========================================

evidence["paclitaxel_comparison"] = (
    "FCIBC02PR resistant derivative versus FCIBC02 parental"
)

evidence["palbociclib_comparison"] = (
    "Pal-treated versus control; treatment response "
    "is not confirmed resistance"
)

evidence["clinical_cohort_note"] = (
    "GSE164458: previously analysed candidate cohort; "
    "not untouched validation"
)

evidence["discovery_limitation"] = (
    "Independent biological replicates not established "
    "for the parental/resistant cell-line comparison"
)

evidence["cross_drug_limitation"] = (
    "Comparisons differ biologically; shared control cells "
    "and cell-line/batch confounding limit inference"
)

evidence["clinical_evidence_status"] = evidence[
    "clinical_adjusted_p"
].apply(
    lambda p: (
        "FDR-significant in existing analysis"
        if pd.notna(p) and p < 0.05
        else "Not FDR-significant in existing analysis"
        if pd.notna(p)
        else "No existing clinical result"
    )
)

# ==========================================
# 10. SAVE FINAL EVIDENCE MATRIX
# ==========================================

evidence = evidence.sort_values("gene")
evidence.to_csv(OUTPUT_FILE, index=False)

print("=" * 60)
print("SC KINOME-RX EVIDENCE MATRIX COMPLETED")
print("=" * 60)

print("\nNumber of unique genes:", evidence["gene"].nunique())
print("Output file:")
print(OUTPUT_FILE)

print("\nClinical evidence status:")
print(evidence["clinical_evidence_status"].value_counts())

print("\nGenes with clinical results:")
print(
    evidence.loc[
        evidence["clinical_OR"].notna(),
        [
            "gene",
            "clinical_OR",
            "clinical_raw_p",
            "clinical_adjusted_p",
            "clinical_evidence_status",
        ],
    ].to_string(index=False)
)

print(
    "\nIMPORTANT: This matrix consolidates previously calculated "
    "results. It does not create new validation, independent "
    "replication, or proof of conserved resistance mechanisms."
)
