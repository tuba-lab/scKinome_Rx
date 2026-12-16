
import gzip
import pandas as pd
from pathlib import Path

counts_path = Path("data/GSE131984_scRNA_counts (1).txt.gz")
metadata_path = Path("data/GSE131984_scRNA_metadata.txt")

print("Reading count-matrix header...")

with gzip.open(counts_path, "rt") as f:
    header = f.readline().rstrip("\r\n").split("\t")

cell_ids = header[1:]
print("Genes/cells format: genes in rows, cells in columns")
print("Number of cell columns:", len(cell_ids))
print("Unique cell IDs:", len(set(cell_ids)))

print("\nReading metadata...")
metadata = pd.read_csv(metadata_path, sep="\t", index_col=0)
metadata.index = metadata.index.astype(str)

print("Metadata rows:", len(metadata))
print("Unique metadata cell IDs:", metadata.index.nunique())

counts_set = set(cell_ids)
metadata_set = set(metadata.index)

print("\nCell-ID matching audit")
print("Count cells missing metadata:", len(counts_set - metadata_set))
print("Metadata cells missing counts:", len(metadata_set - counts_set))
print("Matched cell IDs:", len(counts_set & metadata_set))

print("\nCondition counts:")
print(metadata["orig.ident"].value_counts().to_string())

print("\nFirst five cell IDs:", cell_ids[:5])
