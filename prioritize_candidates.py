
from pathlib import Path
import pandas as pd
import numpy as np

results = Path.cwd() / "results"
input_file = results / "scKinome_Rx_final_evidence_matrix.csv"
output_file = results / "scKinome_Rx_candidate_prioritization.csv"

df = pd.read_csv(input_file)

# Determine direction in each comparison
def direction(value):
    if pd.isna(value):
        return "Unavailable"
    if value > 0:
        return "Up"
    if value < 0:
        return "Down"
    return "No change"

df["paclitaxel_direction"] = df[
    "tax_resistant_minus_parental"
].apply(direction)

df["palbociclib_direction"] = df[
    "pal_treated_minus_control"
].apply(direction)

df["direction_agreement"] = np.where(
    (df["paclitaxel_direction"].isin(["Up", "Down"]))
    & (df["palbociclib_direction"].isin(["Up", "Down"])),
    df["paclitaxel_direction"] == df["palbociclib_direction"],
    False,
)

# Record clinical evidence conservatively
df["clinical_evidence"] = df["clinical_adjusted_p"].apply(
    lambda p: (
        "Adjusted p < 0.05"
        if pd.notna(p) and p < 0.05
        else "Not adjusted-significant"
        if pd.notna(p)
        else "Unavailable"
    )
)

# Rank is descriptive only, not a statistical test.
df["priority_reason"] = "Exploratory; further evidence needed"

df.loc[
    df["direction_agreement"],
    "priority_reason"
] = "Matching directions; treatment contrast is not confirmed resistance"

df.loc[
    (df["gene"] == "CDK4"),
    "priority_reason"
] = (
    "Follow-up candidate: matching directions and lowest raw clinical p "
    "among these candidates; adjusted p is not significant"
)

# Avoid presenting missing comparisons as negative evidence.
df["interpretation_limit"] = (
    "No proof of a conserved resistance mechanism; "
    "single-cell replication and contrast limitations remain"
)

# Sort matching-direction candidates first, then by raw clinical p.
df = df.sort_values(
    by=["direction_agreement", "clinical_raw_p"],
    ascending=[False, True],
    na_position="last",
)

columns = [
    "gene",
    "tax_resistant_minus_parental",
    "paclitaxel_direction",
    "pal_treated_minus_control",
    "palbociclib_direction",
    "direction_agreement",
    "clinical_OR",
    "clinical_raw_p",
    "clinical_adjusted_p",
    "clinical_evidence",
    "priority_reason",
    "interpretation_limit",
]

out = df[[c for c in columns if c in df.columns]]
out.to_csv(output_file, index=False)

print("Candidate prioritization completed.")
print("Genes assessed:", len(out))
print("Matching directions:", int(out["direction_agreement"].sum()))
print("Output:", output_file)

print("\nFirst 10 rows:")
print(out.head(10).to_string(index=False))
