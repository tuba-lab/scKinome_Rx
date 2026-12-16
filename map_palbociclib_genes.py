
import scanpy as sc
import pandas as pd
import mygene
from pathlib import Path

adata = sc.read_h5ad("data/palbociclib.h5ad")

ids = [str(g).split(".")[0] for g in adata.var_names]

print("Total Ensembl IDs:", len(ids))
print("Querying gene annotation service...")

mg = mygene.MyGeneInfo()

result = mg.querymany(
    ids,
    scopes="ensembl.gene",
    fields="symbol",
    species="human",
    as_dataframe=False,
    verbose=False
)

mapping = pd.DataFrame([
    {
        "ensembl_id": item.get("query"),
        "gene_symbol": item.get("symbol")
    }
    for item in result
])

Path("results").mkdir(exist_ok=True)
mapping.to_csv(
    "results/palbociclib_ensembl_to_symbol.csv",
    index=False
)

print("Mapped IDs:", mapping["gene_symbol"].notna().sum())
print("\nCandidate genes found:")

candidates = [
    "CDK4", "CDK6", "ABL2", "AKT2", "AKT3",
    "PIK3CA", "PIK3R3", "MTOR", "MAPK6",
    "MAPK7", "MAPK13", "MAPK15", "CDK9",
    "CDK12", "CDK16", "CDK18", "CDK19"
]

print(
    mapping[mapping["gene_symbol"].isin(candidates)]
    .drop_duplicates()
    .to_string(index=False)
)

