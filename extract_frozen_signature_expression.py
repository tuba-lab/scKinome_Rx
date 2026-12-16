
from pathlib import Path
import pandas as pd

ROOT = Path.cwd()
DATA = ROOT / "data"
RESULTS = ROOT / "results"

MATRIX_FILE = (
    DATA / "GSE164458_BrighTNess_RNAseq_log2_Processed_ASTOR.txt"
)
METADATA_FILE = RESULTS / "GSE164458_matched_metadata.csv"
OUTPUT_FILE = RESULTS / "GSE164458_frozen_six_gene_expression.csv"

GENES = ["CDK4", "DUSP4", "JUN", "CDK6", "DUSP1", "FOS"]

for path in [MATRIX_FILE, METADATA_FILE]:
    if not path.exists():
        raise FileNotFoundError(f"Missing file: {path}")

# Read the expression matrix.
# Rows are genes; columns are patient sample IDs.
print("Reading the original expression matrix...")
matrix = pd.read_csv(MATRIX_FILE, sep="\t", index_col=0)

matrix.index = matrix.index.astype(str).str.upper()

# Check that each frozen gene occurs exactly once.
missing = [g for g in GENES if g not in matrix.index]

if missing:
    raise ValueError(f"Genes missing from expression matrix: {missing}")

if not matrix.index.is_unique:
    raise ValueError(
        "Gene identifiers are duplicated. Resolve duplicates before extraction."
    )

# Extract six genes and transpose to one row per patient.
expression = matrix.loc[GENES].T
expression.index.name = "sample_id"
expression = expression.reset_index()

print("Extracted expression shape:", expression.shape)

# Read patient metadata.
metadata = pd.read_csv(METADATA_FILE)

required = ["sample_id", "pathologic_complete_response"]

missing_columns = [c for c in required if c not in metadata.columns]
if missing_columns:
    raise ValueError(
        f"Required metadata columns missing: {missing_columns}"
    )

# Ensure patient identifiers match before merging.
expression["sample_id"] = expression["sample_id"].astype(str)
metadata["sample_id"] = metadata["sample_id"].astype(str)

if metadata["sample_id"].duplicated().any():
    raise ValueError("Metadata contains duplicate sample_id values.")

if expression["sample_id"].duplicated().any():
    raise ValueError("Expression matrix contains duplicate sample IDs.")

# Merge expression and clinical labels.
merged = expression.merge(
    metadata,
    on="sample_id",
    how="left",
    validate="one_to_one",
    indicator=True,
)

print("\nPatient matching:")
print(merged["_merge"].value_counts().to_string())

unmatched = merged["_merge"] != "both"

if unmatched.any():
    print("\nUnmatched expression sample IDs:")
    print(merged.loc[unmatched, "sample_id"].head(20).to_string(index=False))

merged = merged.drop(columns="_merge")

# Save the extracted table.
merged.to_csv(OUTPUT_FILE, index=False)

print("\nOutput file:", OUTPUT_FILE)
print("Output shape:", merged.shape)

print("\nResponse counts:")
print(merged["pathologic_complete_response"].value_counts(dropna=False))

print("\nGene expression preview:")
print(merged[["sample_id"] + GENES].head().to_string(index=False))

print(
    "\nNote: expression values are from the existing processed log2 matrix. "
    "No model has been fitted and no genes have been reselected."
)
