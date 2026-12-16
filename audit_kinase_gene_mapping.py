
import pandas as pd
from pathlib import Path

mapping_file = Path("results/gencode_paclitaxel_gene_mapping.csv")

df = pd.read_csv(mapping_file)

candidate_genes = [
    "CDK4", "CDK6", "CDK5", "CDK9", "CDK12",
    "ABL2", "AKT2", "AKT3", "MAPK13", "MAPK15",
    "PIK3R5", "PIK3C2A", "EGFR", "ERBB2", "MTOR",
    "BRAF", "RAF1", "JAK1", "JAK2", "SRC"
]

print("\n========== KINASE GENE MAPPING AUDIT ==========\n")

for gene in candidate_genes:
    matches = df[df["gene_symbol"] == gene]

    if len(matches) > 0:
        print(f"{gene}: FOUND | {len(matches)} Ensembl ID(s)")
        print("  ", matches["ensembl_id"].tolist())
    else:
        print(f"{gene}: NOT FOUND")

print("\n========== UNMAPPED GENE EXAMPLES ==========")

unmapped = df[df["gene_symbol"].isna()]

print("Total unmapped:", len(unmapped))
print(unmapped["ensembl_id"].head(20).to_string(index=False))

print("\n========== DUPLICATE SYMBOL CHECK ==========")

mapped = df.dropna(subset=["gene_symbol"])

duplicates = mapped[
    mapped.duplicated("gene_symbol", keep=False)
].sort_values("gene_symbol")

print("Genes with multiple Ensembl IDs:",
      duplicates["gene_symbol"].nunique())

print(duplicates.head(30).to_string(index=False))

print("\nAudit completed.")
