
import gzip
import re
import pandas as pd
import scanpy as sc
from pathlib import Path

# Project paths
gtf_file = Path("data/gencode.v50.annotation.gtf.gz")
h5ad_file = Path("data/paclitaxel.h5ad")
output_file = Path("results/gencode_paclitaxel_gene_mapping.csv")

print("Reading GENCODE annotation...")

# Extract Ensembl gene IDs and gene symbols
gene_mapping = {}

with gzip.open(gtf_file, "rt") as file:
    for line in file:
        if line.startswith("#"):
            continue

        fields = line.rstrip("\n").split("\t")

        if len(fields) < 9 or fields[2] != "gene":
            continue

        attributes = fields[8]

        gene_id = re.search(r'gene_id "([^"]+)"', attributes)
        gene_name = re.search(r'gene_name "([^"]+)"', attributes)

        if gene_id and gene_name:
            clean_id = gene_id.group(1).split(".")[0]
            gene_mapping[clean_id] = gene_name.group(1)

print("Total genes in GENCODE:", len(gene_mapping))

print("\nReading Paclitaxel dataset...")

adata = sc.read_h5ad(h5ad_file, backed="r")

ensembl_ids = pd.Index(adata.var_names.astype(str))

# Create mapping for the integrated dataset
results = pd.DataFrame({
    "ensembl_id": ensembl_ids,
})

results["clean_ensembl_id"] = (
    results["ensembl_id"].str.split(".").str[0]
)

results["gene_symbol"] = (
    results["clean_ensembl_id"].map(gene_mapping)
)

results["mapping_status"] = results["gene_symbol"].notna().map(
    {True: "MAPPED", False: "NOT_FOUND"}
)

# Save results
output_file.parent.mkdir(parents=True, exist_ok=True)
results.to_csv(output_file, index=False)

mapped = results["gene_symbol"].notna().sum()
unmapped = results["gene_symbol"].isna().sum()

print("\n========== MAPPING SUMMARY ==========")
print("Total Ensembl IDs:", len(results))
print("Mapped:", mapped)
print("Not found:", unmapped)
print("Mapping percentage:", round(mapped / len(results) * 100, 2), "%")
print("\nSaved:", output_file)

adata.file.close()
