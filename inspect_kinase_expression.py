
from pathlib import Path

import pandas as pd
import scanpy as sc

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"
RESULTS = ROOT / "results"
RESULTS.mkdir(exist_ok=True)

adata = sc.read_h5ad(DATA / "GSE163836_normalized.h5ad")

# Initial candidate list; this is a screening list, not a
# comprehensive curated kinase catalogue.
patterns = (
    r"^(AKT[0-9]*|MAPK[0-9]*|CDK[0-9]*|"
    r"SRC|JAK[0-9]*|ABL[0-9]*|"
    r"PIK3[A-Z0-9]*|MTOR|ERK[0-9]*)$"
)

genes = adata.var_names.to_series()
selected = genes.str.match(patterns, case=False)
candidate_genes = genes[selected].tolist()

print("Candidate genes found:", len(candidate_genes))
print(candidate_genes)

# Save the candidates for the next analysis stage.
pd.DataFrame({"gene": candidate_genes}).to_csv(
    RESULTS / "candidate_kinase_genes.csv",
    index=False,
)

print("\nSaved results/candidate_kinase_genes.csv")
