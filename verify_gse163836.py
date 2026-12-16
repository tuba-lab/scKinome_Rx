
from pathlib import Path

import pandas as pd
from scipy.io import mmread

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"

matrix = mmread(DATA / "GSE163836_expression_matrix.mtx")
genes = pd.read_csv(DATA / "GSE163836_gene_names.txt", header=None)[0]
cells = pd.read_csv(DATA / "GSE163836_cell_ids.txt", header=None)[0]
groups = pd.read_csv(DATA / "GSE163836_cell_groups.txt", header=None)[0]

assert matrix.shape == (len(genes), len(cells))
assert len(cells) == len(groups)
assert cells.is_unique
assert genes.is_unique

print("Dataset verification passed.")
print("Matrix shape (genes x cells):", matrix.shape)
print("Unique genes:", genes.nunique())
print("Unique cells:", cells.nunique())
print("\nBiological group counts:")
print(groups.value_counts())

metadata = pd.DataFrame({
    "cell_id": cells,
    "group": groups
})
metadata.to_csv(DATA / "GSE163836_cell_metadata.csv", index=False)
print("\nSaved data/GSE163836_cell_metadata.csv")
