
import pandas as pd
from pathlib import Path

expression_file = (
    "data/GSE164458_BrighTNess_RNAseq_log2_Processed_ASTOR.txt"
)
metadata_file = "results/GSE164458_matched_metadata.csv"

genes = [
    "CDK4", "CDK6", "ABL2", "AKT2", "AKT3",
    "PIK3CA", "PIK3R3", "MTOR", "MAPK6", "MAPK7",
    "MAPK13", "MAPK15", "CDK9", "CDK12",
    "CDK16", "CDK18", "CDK19"
]

# Load expression matrix and patient metadata
expr = pd.read_csv(expression_file, sep="\t")
meta = pd.read_csv(metadata_file)

# Convert expression matrix from genes x patients
# into patients x genes
expr = expr.set_index("Sample")
expr.index = expr.index.astype(str)
expr = expr.loc[expr.index.isin(genes)].T
expr.index.name = "sample_id"

# Confirm that every candidate gene was extracted
missing = sorted(set(genes) - set(expr.columns))
if missing:
    raise ValueError(f"Missing candidate genes: {missing}")

# Match patient expression with clinical information
meta["sample_id"] = meta["sample_id"].astype(str)
merged = meta.merge(
    expr.reset_index(),
    on="sample_id",
    how="inner",
    validate="one_to_one"
)

print("Matched patients:", len(merged))
print("Candidate genes:", len(genes))
print("\nResponse counts:")
print(merged["pathologic_complete_response"].value_counts())
print("\nTreatment arms:")
print(merged["planned_arm_code"].value_counts())

# Save the patient-by-gene expression table with metadata
Path("results").mkdir(exist_ok=True)
output = "results/GSE164458_candidate_expression_with_metadata.csv"
merged.to_csv(output, index=False)

print(f"\nSaved: {output}")
print("\nFirst five rows:")
print(merged[["sample_id", "pathologic_complete_response",
              "planned_arm_code"] + genes[:4]].head())
