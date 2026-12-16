
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parent
RESULTS = ROOT / "results"
OUTPUT = RESULTS / "scKinome_Rx_evidence_table.csv"

# Load existing results
discovery = pd.read_csv(
    RESULTS / "kinase_candidate_summary.csv"
)

clinical = pd.read_csv(
    RESULTS / "GSE164458_arm_adjusted_gene_models.csv"
)

# Keep only the fields needed for the evidence table
discovery = discovery[
    [
        "gene",
        "rank",
        "logfoldchanges",
        "pvals_adj",
        "parental_mean",
        "FCIBC02PR_mean",
        "SUM149PR_mean",
    ]
]

clinical = clinical[
    [
        "gene",
        "n_patients",
        "odds_ratio_per_expression_unit",
        "OR_CI_lower",
        "OR_CI_upper",
        "p_value",
        "adjusted_p_value",
    ]
]

# Merge by gene
evidence = discovery.merge(
    clinical,
    on="gene",
    how="left",
    validate="one_to_one",
)

# Describe the current evidence without claiming validation
evidence["discovery_direction"] = evidence[
    "logfoldchanges"
].apply(
    lambda x: (
        "Increased in resistant derivative"
        if x > 0
        else "Decreased in resistant derivative"
        if x < 0
        else "No change"
    )
)

evidence["clinical_FDR_significant"] = (
    evidence["adjusted_p_value"] < 0.05
)

evidence["interpretation"] = (
    "Exploratory candidate; independent validation "
    "not established"
)

evidence = evidence.sort_values("rank")
evidence.to_csv(OUTPUT, index=False)

print("Evidence table created:", OUTPUT)
print("Genes:", len(evidence))
print(
    "Clinical FDR-significant genes:",
    int(evidence["clinical_FDR_significant"].sum()),
)
print("\nPreview:")
print(evidence.head(10).to_string(index=False))
