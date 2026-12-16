
import gzip
import pandas as pd
from pathlib import Path

counts_path = Path("data/GSE131984_scRNA_counts (1).txt.gz")
metadata_path = Path("data/GSE131984_scRNA_metadata.txt")
output_path = Path("results/GSE131984_matched_metadata.csv")

with gzip.open(counts_path, "rt") as f:
    count_cells = f.readline().rstrip("\r\n").split("\t")[1:]

metadata = pd.read_csv(metadata_path, sep="\t", index_col=0)
metadata.index = metadata.index.astype(str)

# Keep metadata records that have corresponding expression data.
matched_metadata = metadata.loc[
    metadata.index.isin(count_cells)
].copy()

# Preserve the expression matrix's cell order.
matched_metadata = matched_metadata.loc[count_cells]

output_path.parent.mkdir(parents=True, exist_ok=True)
matched_metadata.to_csv(output_path, index_label="cell_id")

print("Original metadata records:", len(metadata))
print("Matched metadata records:", len(matched_metadata))
print("Unmatched metadata records:", len(metadata) - len(matched_metadata))
print("\nMatched condition counts:")
print(matched_metadata["orig.ident"].value_counts().to_string())
print("\nSaved:", output_path)
