
import scanpy as sc
import pandas as pd
from pathlib import Path

# Project location
PROJECT = Path(r"C:\Users\SAMSUNG\Desktop\scKinome_Rx")
DATA = PROJECT / "data"
RESULTS = PROJECT / "results"

RESULTS.mkdir(exist_ok=True)

FILE = DATA / "paclitaxel.h5ad"

print("\nLoading dataset...")
adata = sc.read_h5ad(FILE)

metadata = adata.obs.copy()

# ------------------------------------------
# 1. RESPONSE DISTRIBUTION
# ------------------------------------------

print("\n========== RESPONSE DISTRIBUTION ==========")

print(metadata["response"].value_counts())

# ------------------------------------------
# 2. RESPONSE VS CELL LINE
# ------------------------------------------

print("\n========== RESPONSE VS CELL LINE ==========")

response_cellline = pd.crosstab(
    metadata["cell_type"],
    metadata["response"],
    margins=True
)

print(response_cellline)

response_cellline.to_csv(
    RESULTS / "response_vs_cell_line.csv"
)

# ------------------------------------------
# 3. RESPONSE VS BATCH
# ------------------------------------------

print("\n========== RESPONSE VS BATCH ==========")

response_batch = pd.crosstab(
    metadata["batch"],
    metadata["response"],
    margins=True
)

print(response_batch)

response_batch.to_csv(
    RESULTS / "response_vs_batch.csv"
)

# ------------------------------------------
# 4. CELL LINE VS BATCH
# ------------------------------------------

print("\n========== CELL LINE VS BATCH ==========")

cellline_batch = pd.crosstab(
    metadata["cell_type"],
    metadata["batch"],
    margins=True
)

print(cellline_batch)

cellline_batch.to_csv(
    RESULTS / "cellline_vs_batch.csv"
)

# ------------------------------------------
# 5. SAMPLE-RELATED METADATA
# ------------------------------------------

print("\n========== SAMPLE IDENTIFIER SEARCH ==========")

sample_keywords = [
    "sample",
    "patient",
    "orig.ident",
    "donor",
    "replicate",
    "library",
    "specimen"
]

sample_columns = [
    col for col in metadata.columns
    if any(word in col.lower() for word in sample_keywords)
]

print("Potential sample columns:", sample_columns)

if sample_columns:

    sample_info = metadata[sample_columns].copy()

    sample_info.to_csv(
        RESULTS / "potential_sample_identifiers.csv"
    )

    print(sample_info.nunique(dropna=False))

else:
    print("No explicit sample identifier found in adata.obs.")

# ------------------------------------------
# 6. CELL ID INSPECTION
# ------------------------------------------

print("\n========== CELL ID EXAMPLES ==========")

print(metadata.index[:20].tolist())

# ------------------------------------------
# 7. DATASET UNS INFORMATION
# ------------------------------------------

print("\n========== DATASET UNS KEYS ==========")

print(list(adata.uns.keys()))

with open(
    RESULTS / "paclitaxel_uns_keys.txt",
    "w",
    encoding="utf-8"
) as f:

    for key in adata.uns.keys():
        f.write(f"{key}\n")

# ------------------------------------------
# 8. SAVE COMPLETE AUDIT
# ------------------------------------------

print("\n========== AUDIT COMPLETED ==========")

print("Generated files:")

for name in [
    "response_vs_cell_line.csv",
    "response_vs_batch.csv",
    "cellline_vs_batch.csv",
    "potential_sample_identifiers.csv",
    "paclitaxel_uns_keys.txt"
]:

    path = RESULTS / name

    if path.exists():
        print(path.name)

print("\nResults folder:", RESULTS)
