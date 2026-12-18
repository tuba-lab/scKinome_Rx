
from pathlib import Path
import pandas as pd
import numpy as np

ROOT = Path(__file__).resolve().parents[1]

RESULTS_FILE = (
    ROOT / "results" / "GSE206242_DESeq2"
    / "GSE206242_DESeq2_all_genes.csv"
)

SIGNATURE_FILE = (
    ROOT / "results"
    / "scKinome_Rx_frozen_candidate_signature.csv"
)

OUTPUT_FILE = (
    ROOT / "results"
    / "GSE206242_frozen_signature_comparison.csv"
)

# Load existing results
results = pd.read_csv(RESULTS_FILE)
signature = pd.read_csv(SIGNATURE_FILE)

# Keep the six pre-specified candidates
comparison = signature[
    ["gene", "tier", "expected_direction_FCIBC02PR_vs_FCIBC02"]
].merge(
    results[
        ["Gene", "baseMean", "log2FoldChange", "pvalue", "padj"]
    ],
    left_on="gene",
    right_on="Gene",
    how="left"
)

# Determine observed direction
comparison["observed_direction_GSE206242"] = np.select(
    [
        comparison["log2FoldChange"] > 0,
        comparison["log2FoldChange"] < 0
    ],
    ["Up", "Down"],
    default="No change"
)

# Compare directions
comparison["direction_match"] = (
    comparison["expected_direction_FCIBC02PR_vs_FCIBC02"]
    == comparison["observed_direction_GSE206242"]
)

# Statistical significance
comparison["FDR_significant"] = (
    comparison["padj"].notna() &
    (comparison["padj"] < 0.05)
)

comparison["interpretation"] = np.where(
    comparison["FDR_significant"] & comparison["direction_match"],
    "Significant change; direction matches",
    np.where(
        comparison["FDR_significant"],
        "Significant change; direction differs",
        np.where(
            comparison["direction_match"],
            "Direction matches; not FDR-significant",
            "No significant directional confirmation"
        )
    )
)

comparison = comparison.drop(columns=["Gene"])

comparison.to_csv(OUTPUT_FILE, index=False)

print("\nGSE206242 FROZEN SIGNATURE COMPARISON")
print(comparison.to_string(index=False))

print("\nSaved to:", OUTPUT_FILE)
