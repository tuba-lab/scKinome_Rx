
import gzip
import pandas as pd

counts_path = "data/GSE131984_scRNA_counts (1).txt.gz"
metadata_path = "data/GSE131984_scRNA_metadata.txt"

with gzip.open(counts_path, "rt") as f:
    count_cells = f.readline().rstrip("\r\n").split("\t")[1:]

metadata = pd.read_csv(metadata_path, sep="\t", index_col=0)
metadata.index = metadata.index.astype(str)

count_set = set(count_cells)
metadata_set = set(metadata.index)

missing = sorted(metadata_set - count_set)

print("Metadata cell IDs missing from the count matrix:")
for cell_id in missing:
    print(cell_id)
    print(metadata.loc[cell_id])

print("\nDuplicate metadata cell IDs:", metadata.index.duplicated().sum())
print("Duplicate count-matrix cell IDs:", len(count_cells) - len(count_set))
