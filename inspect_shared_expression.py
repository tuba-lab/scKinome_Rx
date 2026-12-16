
from pathlib import Path
import scanpy as sc
import numpy as np
from scipy import sparse

BASE = Path(__file__).resolve().parent
DATA = BASE / "data"

pac = sc.read_h5ad(DATA / "paclitaxel.h5ad")
pal = sc.read_h5ad(DATA / "palbociclib.h5ad")

shared = pac.obs_names.intersection(pal.obs_names)
genes = pac.var_names.intersection(pal.var_names)

A = pac[shared, genes].X
B = pal[shared, genes].X

if sparse.issparse(A):
    A = A.toarray()
if sparse.issparse(B):
    B = B.toarray()

print("Shared cells:", len(shared))
print("Shared genes:", len(genes))
print("Exact expression match:", np.array_equal(A, B))
print("Maximum absolute difference:", np.max(np.abs(A - B)))

print("\nPaclitaxel true zero fraction:", np.mean(A == 0))
print("Palbociclib true zero fraction:", np.mean(B == 0))

