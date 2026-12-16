
from pathlib import Path
import scanpy as sc
import pandas as pd

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"
RESULTS = ROOT / "results"

prepared = sc.read_h5ad(
    DATA / "GSE163836_prepared.h5ad",
    backed="r"
)

integrated = sc.read_h5ad(
    DATA / "paclitaxel.h5ad",
    backed="r"
)

# Important scKinome-Rx candidate genes
candidate_genes = [
    "CDK4",
    "CDK6",
    "CDK5",
    "CDK9",
    "CDK12",
    "ABL2",
    "AKT2",
    "AKT3",
    "MAPK13",
    "MAPK15",
    "PIK3R5",
    "PIK3C2A",
    "EGFR",
    "ERBB2",
    "MTOR",
    "BRAF",
    "RAF1",
    "JAK1",
    "JAK2",
    "SRC"
]

prepared_genes = set(
    prepared.var_names.astype(str)
)

integrated_genes = set(
    integrated.var_names.astype(str)
)

# Check exact gene-symbol presence in prepared dataset
rows = []

for gene in candidate_genes:

    prepared_matches = [
        x for x in prepared_genes
        if x.split(".")[0] == gene
    ]

    rows.append({
        "gene_symbol": gene,
        "prepared_dataset": (
            "Present" if prepared_matches else "Not found"
        ),
        "prepared_identifiers": ", ".join(prepared_matches),
        "integrated_ensembl_id": "Not mapped yet"
    })

df = pd.DataFrame(rows)

print("\n========== KINASE GENE PRESENCE AUDIT ==========")
print(df.to_string(index=False))

RESULTS.mkdir(exist_ok=True)

output = RESULTS / "kinase_gene_presence_audit.csv"
df.to_csv(output, index=False)

print("\nSaved:", output)

prepared.file.close()
integrated.file.close()

print("\n========== AUDIT COMPLETED ==========")
