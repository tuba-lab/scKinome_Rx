
import pandas as pd
from pathlib import Path

expression_file = Path(
    "data/GSE164458_BrighTNess_RNAseq_log2_Processed_ASTOR.txt"
)

# Read gene names only, not the full expression matrix
genes = pd.read_csv(
    expression_file,
    sep="\t",
    usecols=["Sample"]
)["Sample"].astype(str).str.strip()

print("Total gene rows:", len(genes))
print("Unique gene names:", genes.nunique())
print("Duplicate gene rows:", genes.duplicated().sum())

# A preliminary kinase panel to check
kinases = [
    "CDK4", "CDK6", "ABL2", "AKT2", "AKT3",
    "PIK3CA", "PIK3R3", "MTOR", "MAPK6",
    "MAPK7", "MAPK13", "MAPK15", "CDK9",
    "CDK12", "CDK16", "CDK18", "CDK19"
]

gene_set = set(genes)
found = [g for g in kinases if g in gene_set]
missing = [g for g in kinases if g not in gene_set]

print("\nCandidate genes found:", len(found), "/", len(kinases))
print(found)
print("\nCandidate genes not found:")
print(missing)

out = Path("results/GSE164458_gene_list.txt")
out.write_text("\n".join(genes.tolist()), encoding="utf-8")
print("\nSaved gene list to:", out)
