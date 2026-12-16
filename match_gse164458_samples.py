
from pathlib import Path
import pandas as pd

expression_file = Path(
    "data/GSE164458_BrighTNess_RNAseq_log2_Processed_ASTOR.txt"
)
metadata_file = Path(
    "results/GSE164458_clinical_metadata.csv"
)

# Read sample IDs from the expression matrix
expr_columns = pd.read_csv(
    expression_file, sep="\t", nrows=0
).columns[1:].astype(str).tolist()

metadata = pd.read_csv(metadata_file, dtype=str)

# Convert titles such as 102001_RNAseq to sample ID 102001
metadata["sample_id"] = (
    metadata["title"]
    .str.replace("_RNAseq", "", regex=False)
    .str.strip()
)

expr_ids = set(expr_columns)
meta_ids = set(metadata["sample_id"])

print("Expression samples:", len(expr_columns))
print("Metadata records:", len(metadata))
print("Unique metadata sample IDs:", len(meta_ids))
print("Expression samples missing metadata:", len(expr_ids - meta_ids))
print("Metadata samples missing expression:", len(meta_ids - expr_ids))

# Create a matched metadata table in expression-column order
matched = pd.DataFrame({"sample_id": expr_columns})
matched = matched.merge(
    metadata,
    on="sample_id",
    how="left",
    validate="one_to_one"
)

print("\nMatched response labels:")
print(
    matched["pathologic_complete_response"]
    .value_counts(dropna=False)
)

print("\nMissing response labels:", 
      matched["pathologic_complete_response"].isna().sum())

out = Path("results/GSE164458_matched_metadata.csv")
matched.to_csv(out, index=False)
print("\nSaved:", out)
