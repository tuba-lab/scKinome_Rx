import scanpy as sc
import pandas as pd

adata = sc.read_h5ad("data/paclitaxel.h5ad", backed="r")

obs = adata.obs[["response", "cell_type", "batch"]].copy()

print("Response by cell type:")
print(pd.crosstab(
    obs["cell_type"],
    obs["response"],
    margins=True
).to_string())

print("\nResponse by batch:")
print(pd.crosstab(
    obs["batch"],
    obs["response"],
    margins=True
).to_string())

print("\nResponse by cell type and batch:")
print(pd.crosstab(
    [obs["cell_type"], obs["batch"]],
    obs["response"],
    margins=True
).to_string())

adata.file.close()
