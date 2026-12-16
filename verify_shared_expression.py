
import scanpy as sc
import numpy as np
from scipy import sparse

pac = sc.read_h5ad("data/paclitaxel.h5ad")
pal = sc.read_h5ad("data/palbociclib.h5ad")

shared_ids = pac.obs_names.intersection(pal.obs_names)

print("Shared cells:", len(shared_ids))

# Align the shared cells
pac_shared = pac[shared_ids, :]
pal_shared = pal[shared_ids, :]

# Find common gene IDs
common_genes = pac.var_names.intersection(pal.var_names)

print("Common genes:", len(common_genes))

# Select a manageable subset for comparison
common_genes = common_genes[:100]

pac_small = pac_shared[:, common_genes].X
pal_small = pal_shared[:, common_genes].X

if sparse.issparse(pac_small):
    pac_small = pac_small.toarray()
if sparse.issparse(pal_small):
    pal_small = pal_small.toarray()

pac_small = np.asarray(pac_small)
pal_small = np.asarray(pal_small)

difference = np.abs(pac_small - pal_small)

print("\nShared-cell expression comparison")
print("Maximum absolute difference:", difference.max())
print("Mean absolute difference:", difference.mean())
print("Fraction exactly equal:", np.mean(pac_small == pal_small))

if np.allclose(pac_small, pal_small, rtol=1e-5, atol=1e-6):
    print("\nResult: Expression values agree for the tested cells and genes.")
else:
    print("\nResult: Expression values differ; investigate processing.")
