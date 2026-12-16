
from pathlib import Path
import pandas as pd

root = Path.cwd()
results = root / "results"
data = root / "data"

candidate_file = results / "scKinome_Rx_frozen_candidate_signature.csv"
clinical_file = results / "GSE164458_candidate_expression_with_metadata.csv"
matrix_file = data / "GSE164458_BrighTNess_RNAseq_log2_Processed_ASTOR.txt"

candidates = pd.read_csv(candidate_file)
clinical = pd.read_csv(clinical_file)

genes = candidates["gene"].astype(str).str.upper().tolist()

print("=" * 60)
print("FROZEN GENE AVAILABILITY AUDIT")
print("=" * 60)

print("\nFrozen genes:", genes)

clinical_genes = {c.upper() for c in clinical.columns}
print("\nPresent in current clinical expression table:")
print([g for g in genes if g in clinical_genes])

print("\nMissing from current clinical expression table:")
print([g for g in genes if g not in clinical_genes])

if not matrix_file.exists():
    raise FileNotFoundError(f"Original expression matrix not found: {matrix_file}")

# Read only the header first, avoiding loading the large matrix.
header = pd.read_csv(matrix_file, sep="\t", nrows=0)
matrix_columns = {str(c).upper(): c for c in header.columns}

print("\nOriginal expression matrix columns:", len(header.columns))

print("\nFrozen genes present as matrix columns:")
print([g for g in genes if g in matrix_columns])

print("\nFrozen genes absent as matrix columns:")
print([g for g in genes if g not in matrix_columns])

print(
    "\nNote: gene symbols may be stored as row identifiers rather "
    "than columns. If so, the row-index audit is needed next."
)
