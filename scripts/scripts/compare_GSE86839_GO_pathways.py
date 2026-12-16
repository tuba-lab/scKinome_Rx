
from pathlib import Path
import pandas as pd
import re

# =====================================================
# 1. PATHS
# =====================================================

BASE_DIR = Path(__file__).resolve().parents[2]

ORIGINAL_DIR = (
    BASE_DIR
    / "results"
    / "GSE86839_limma"
    / "pathway_enrichment_verified"
)

SIMES_DIR = (
    BASE_DIR
    / "results"
    / "GSE86839_limma"
    / "simes_sensitivity"
)

OUTPUT_DIR = (
    BASE_DIR
    / "results"
    / "GSE86839_limma"
    / "pathway_comparison"
)

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

FDR_CUTOFF = 0.05

COMPARISONS = [
    "acquired_up",
    "acquired_down",
    "residual_up",
    "residual_down"
]


# =====================================================
# 2. LOAD AND STANDARDISE RESULTS
# =====================================================

def load_results(folder, comparison):

    filepath = folder / f"{comparison}_GO_BP_all_results.csv"

    if not filepath.exists():
        print(f"File missing: {filepath}")
        return pd.DataFrame()

    df = pd.read_csv(filepath)

    required = ["Term", "Adjusted P-value"]

    for column in required:
        if column not in df.columns:
            raise ValueError(
                f"{filepath.name} does not contain {column}"
            )

    df["Adjusted P-value"] = pd.to_numeric(
        df["Adjusted P-value"],
        errors="coerce"
    )

    df = df.dropna(subset=["Adjusted P-value"])

    # Extract GO identifier for reliable pathway matching
    df["GO_ID"] = df["Term"].astype(str).str.extract(
        r"(GO:\d+)"
    )

    # Use GO ID as the matching key
    # Fall back to normalised term if GO ID is unavailable
    df["Match_ID"] = df["GO_ID"]

    missing_id = df["Match_ID"].isna()

    df.loc[missing_id, "Match_ID"] = (
        df.loc[missing_id, "Term"]
        .astype(str)
        .str.lower()
        .str.strip()
    )

    # Keep one entry per pathway
    df = (
        df.sort_values("Adjusted P-value")
        .drop_duplicates("Match_ID")
    )

    return df


# =====================================================
# 3. COMPARE ORIGINAL AND SIMES RESULTS
# =====================================================

all_comparisons = []

for comparison in COMPARISONS:

    print("\n" + "=" * 65)
    print("COMPARISON:", comparison.upper())
    print("=" * 65)

    original = load_results(
        ORIGINAL_DIR,
        comparison
    )

    simes = load_results(
        SIMES_DIR,
        comparison
    )

    if original.empty or simes.empty:
        print("Missing or empty results. Skipping.")
        continue

    # Significant pathways
    original_sig = original[
        original["Adjusted P-value"] < FDR_CUTOFF
    ].copy()

    simes_sig = simes[
        simes["Adjusted P-value"] < FDR_CUTOFF
    ].copy()

    original_ids = set(original_sig["Match_ID"])
    simes_ids = set(simes_sig["Match_ID"])

    shared_ids = original_ids.intersection(simes_ids)
    original_only_ids = original_ids - simes_ids
    simes_only_ids = simes_ids - original_ids

    print("Original significant pathways:", len(original_ids))
    print("Simes significant pathways:", len(simes_ids))
    print("Shared pathways:", len(shared_ids))
    print("Original-only pathways:", len(original_only_ids))
    print("Simes-only pathways:", len(simes_only_ids))

    # Merge results
    merged = original_sig[
        ["Match_ID", "Term", "Adjusted P-value"]
    ].merge(
        simes_sig[
            ["Match_ID", "Adjusted P-value"]
        ],
        on="Match_ID",
        how="outer",
        suffixes=("_Original", "_Simes")
    )

    merged["Comparison"] = comparison

    def classify(match_id):

        if match_id in shared_ids:
            return "Shared"

        elif match_id in original_only_ids:
            return "Original only"

        return "Simes only"

    merged["Status"] = merged["Match_ID"].apply(classify)

    # Add a readable term where available
    original_terms = original.set_index("Match_ID")["Term"].to_dict()
    simes_terms = simes.set_index("Match_ID")["Term"].to_dict()

    merged["Term"] = merged.apply(
        lambda row:
        row["Term"]
        if pd.notna(row["Term"])
        else simes_terms.get(row["Match_ID"], row["Match_ID"]),
        axis=1
    )

    merged = merged[
        [
            "Comparison",
            "Term",
            "Match_ID",
            "Status",
            "Adjusted P-value_Original",
            "Adjusted P-value_Simes"
        ]
    ]

    merged = merged.sort_values(
        ["Status", "Adjusted P-value_Original"],
        na_position="last"
    )

    output_file = (
        OUTPUT_DIR
        / f"{comparison}_pathway_comparison.csv"
    )

    merged.to_csv(output_file, index=False)

    all_comparisons.append(merged)

    # Print the shared pathways
    print("\nTop shared pathways:")

    shared = merged[
        merged["Status"] == "Shared"
    ].sort_values("Adjusted P-value_Simes")

    if not shared.empty:

        print(
            shared[
                [
                    "Term",
                    "Adjusted P-value_Original",
                    "Adjusted P-value_Simes"
                ]
            ].head(10).to_string(index=False)
        )

    else:
        print("No shared significant pathways.")


# =====================================================
# 4. SAVE COMBINED RESULTS
# =====================================================

if all_comparisons:

    combined = pd.concat(
        all_comparisons,
        ignore_index=True
    )

    combined.to_csv(
        OUTPUT_DIR / "ALL_pathway_comparisons.csv",
        index=False
    )

    summary = (
        combined.groupby(
            ["Comparison", "Status"]
        )
        .size()
        .unstack(fill_value=0)
        .reset_index()
    )

    summary.to_csv(
        OUTPUT_DIR / "pathway_comparison_summary.csv",
        index=False
    )

    print("\n========== FINAL SUMMARY ==========\n")
    print(summary.to_string(index=False))

    print("\nSaved combined comparison results.")

else:
    print("No comparisons were completed.")

print("\nOutput folder:")
print(OUTPUT_DIR)

print("\nPATHWAY COMPARISON COMPLETE.")
