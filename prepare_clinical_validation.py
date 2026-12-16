
import pandas as pd
from pathlib import Path

expression_file = (
    "data/GSE164458_BrighTNess_RNAseq_log2_Processed_ASTOR.txt"
)
metadata_file = "results/GSE164458_matched_metadata.csv"

expression = pd.read_csv(expression_file, sep="\t")
metadata = pd.read_csv(metadata_file)

print("Expression matrix shape:", expression.shape)
print("Metadata shape:", metadata.shape)
print("\nExpression columns (first 10):")
print(expression.columns[:10].tolist())
print("\nMetadata columns:")
print(metadata.columns.tolist())

# Identify the gene-symbol column
gene_col = expression.columns[0]
expression[gene_col] = expression[gene_col].astype(str)

# Candidate genes are fixed from discovery analysis
candidates = [
    "CDK4", "CDK6", "ABL2", "AKT2", "AKT3",
    "PIK3CA", "PIK3R3", "MTOR", "MAPK6",
    "MAPK7", "MAPK13", "MAPK15", "CDK9",
    "CDK12", "CDK16", "CDK18", "CDK19"
]

available = set(expression[gene_col])
found = [g for g in candidates if g in available]
missing = [g for g in candidates if g not in available]

print("\nCandidate genes found:", len(found), "of", len(candidates))
print("Found:", found)
print("Missing:", missing)

print("\nClinical response counts:")
if "pathologic_complete_response" in metadata.columns:
    print(
        metadata["pathologic_complete_response"]
        .value_counts(dropna=False)
    )
else:
    print("Check the metadata column name above.")

print("\nTreatment-arm counts:")
if "planned_arm_code" in metadata.columns:
    print(metadata["planned_arm_code"].value_counts(dropna=False))

Path("results").mkdir(exist_ok=True)
pd.DataFrame({
    "candidate_gene": candidates,
    "present_in_clinical_expression": [
        g in available for g in candidates
    ]
}).to_csv(
    "results/clinical_candidate_gene_availability.csv",
    index=False
)

print("\nSaved: results/clinical_candidate_gene_availability.csv")
