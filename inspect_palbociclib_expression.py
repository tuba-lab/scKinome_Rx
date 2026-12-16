
import scanpy as sc
import pandas as pd

adata = sc.read_h5ad("data/palbociclib.h5ad")
mapping = pd.read_csv("results/palbociclib_ensembl_to_symbol.csv")

# Inspect the dataset's cell groups
print("Dataset shape:", adata.shape)
print("\nObservation columns:")
print(adata.obs.columns.tolist())

print("\nDrug groups:")
print(adata.obs["drug"].value_counts(dropna=False))

print("\nResponse labels:")
print(adata.obs["response"].value_counts(dropna=False))

print("\nDrug vs response:")
print(pd.crosstab(adata.obs["drug"], adata.obs["response"]))

# Map Ensembl IDs to gene symbols
symbol_map = (
    mapping.dropna(subset=["gene_symbol"])
    .drop_duplicates("ensembl_id")
    .set_index("ensembl_id")["gene_symbol"]
)

adata.var["gene_symbol"] = [
    symbol_map.get(str(g).split(".")[0], None)
    for g in adata.var_names
]

candidates = [
    "CDK4", "CDK6", "ABL2", "AKT2", "AKT3",
    "PIK3CA", "PIK3R3", "MTOR", "MAPK6",
    "MAPK7", "MAPK13", "MAPK15", "CDK9",
    "CDK12", "CDK16", "CDK18", "CDK19"
]

print("\nCandidate genes present:")
print(
    adata.var.loc[
        adata.var["gene_symbol"].isin(candidates),
        ["gene_symbol"]
    ].to_string()
)

print("\nExpression matrix range:")
print("Minimum:", adata.X.min())
print("Maximum:", adata.X.max())
