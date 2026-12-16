
from pathlib import Path
import pandas as pd

ROOT = Path.cwd()
RESULTS = ROOT / "results"

GENES = ["CDK4", "DUSP4", "JUN", "CDK6", "DUSP1", "FOS"]

# Read existing results only. Do not rerun analyses.
discovery_file = RESULTS / "candidate_reproducibility_discovery.csv"
clinical_file = RESULTS / "frozen_six_gene_arm_adjusted_results.csv"
cross_drug_file = RESULTS / "cross_drug_candidate_differences.csv"

for path in [discovery_file, clinical_file, cross_drug_file]:
    if not path.exists():
        raise FileNotFoundError(f"Required file missing: {path}")

discovery = pd.read_csv(discovery_file)
clinical = pd.read_csv(clinical_file)
cross_drug = pd.read_csv(cross_drug_file)

rows = []

for gene in GENES:
    row = {
        "gene": gene,
        "paclitaxel_resistant_vs_parental_direction": "Unavailable",
        "paclitaxel_mean_difference": None,
        "palbociclib_treated_vs_control_direction": "Unavailable",
        "palbociclib_mean_difference": None,
        "clinical_OR_per_expression_unit": None,
        "clinical_CI95_low": None,
        "clinical_CI95_high": None,
        "clinical_raw_p": None,
        "clinical_FDR": None,
        "evidence_interpretation": "",
    }

    # Paclitaxel: resistant derivative versus parental cells.
    hit = discovery[discovery["gene"] == gene]

    if not hit.empty:
        hit = hit.iloc[0]
        diff = hit["mean_difference_resistant_minus_parental"]

        row["paclitaxel_mean_difference"] = diff
        row["paclitaxel_resistant_vs_parental_direction"] = (
            "Up" if diff > 0 else "Down" if diff < 0 else "No difference"
        )

    # Palbociclib: treated versus control, NOT resistance.
    hit = cross_drug[cross_drug["gene"] == gene]

    if not hit.empty:
        hit = hit.iloc[0]
        diff = hit["palbociclib_treated_minus_control"]

        row["palbociclib_mean_difference"] = diff
        row["palbociclib_treated_vs_control_direction"] = (
            "Up" if diff > 0 else "Down" if diff < 0 else "No difference"
        )

    # Patient-level clinical association, adjusted for treatment arm.
    hit = clinical[clinical["gene"] == gene]

    if not hit.empty:
        hit = hit.iloc[0]
        row["clinical_OR_per_expression_unit"] = (
            hit["odds_ratio_per_expression_unit"]
        )
        row["clinical_CI95_low"] = hit["CI95_low"]
        row["clinical_CI95_high"] = hit["CI95_high"]
        row["clinical_raw_p"] = hit["raw_p"]
        row["clinical_FDR"] = hit["FDR_across_six_genes"]

    row["evidence_interpretation"] = (
        "Paclitaxel comparison is exploratory; "
        "palbociclib is treatment-versus-control, not resistance; "
        "clinical association does not establish drug-specific benefit."
    )

    rows.append(row)

output = pd.DataFrame(rows)

output_file = RESULTS / "scKinome_Rx_frozen_six_gene_evidence_table.csv"
output.to_csv(output_file, index=False)

print("Frozen six-gene evidence table created.")
print("Shape:", output.shape)
print("\n")
print(output.round(4).to_string(index=False))
print("\nSaved to:", output_file)
