
from pathlib import Path

import scanpy as sc
import numpy as np
import pandas as pd
from scipy import sparse

ROOT = Path(__file__).resolve().parent
adata = sc.read_h5ad(ROOT / "data" / "paclitaxel.h5ad")

print("\n========== EXPRESSION BY CELL LINE ==========")

X = adata.X

for cell_line in adata.obs["cell_type"].unique():

    mask = adata.obs["cell_type"].to_numpy() == cell_line

    group = X[mask, :]

    if sparse.issparse(group):
        values = group.data
    else:
        values = np.asarray(group).ravel()

    print(f"\nCELL LINE: {cell_line}")
    print("Number of cells:", int(mask.sum()))

    if values.size:
        print("Minimum:", float(values.min()))
        print("Maximum:", float(values.max()))
        print("Mean:", float(values.mean()))
        print("Median:", float(np.median(values)))
        print("Non-zero values:", int(np.count_nonzero(values)))

print("\n========== EXPRESSION BY RESPONSE ==========")

for response in sorted(adata.obs["response"].unique()):

    mask = adata.obs["response"].to_numpy() == response
    group = X[mask, :]

    if sparse.issparse(group):
        values = group.data
    else:
        values = np.asarray(group).ravel()

    print(f"\nRESPONSE: {response}")
    print("Number of cells:", int(mask.sum()))
    print("Maximum:", float(values.max()))
    print("Mean:", float(values.mean()))
    print("Median:", float(np.median(values)))

print("\n========== COMPLETED ==========")

