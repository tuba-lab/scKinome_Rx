
import gzip
import re
from pathlib import Path

import pandas as pd
import scanpy as sc


# --------------------------------------------------
# FILE PATHS
# --------------------------------------------------

h5ad_path = Path("data/paclitaxel.h5ad")
gtf_path = Path("data/gencode.v50.annotation.gtf.gz")

output_dir = Path("results/Paclitaxel_Gene_Mapping")
output_dir.mkdir(parents=True, exist_ok=True)

# Genes we particularly want to investigate
target_genes = [
    "LYN", "CDK4", "CDK6", "MAP3K8", "PLK2",
    "DUSP1", "DUSP4", "SRC", "FYN", "YES1",
    "LCK", "HCK", "FGR", "JUN", "FOS"
]


# --------------------------------------------------
# STEP 1: LOAD DATASET
# --------------------------------------------------

print("\nLoading Paclitaxel dataset...")

adata = sc.read_h5ad(h5ad_path)

dataset_ids = pd.Index(adata.var_names.astype(str))

# Remove Ensembl version suffixes for matching
dataset_ids_clean = dataset_ids.str.replace(
    r"\.\d+$", "", regex=True
)

print("Dataset shape:", adata.shape)
print("Unique Ensembl IDs:", dataset_ids_clean.nunique())


# --------------------------------------------------
# STEP 2: READ GENCODE GTF ANNOTATION
# --------------------------------------------------

print("\nReading GENCODE annotation...")

gene_mapping = {}

with gzip.open(gtf_path, "rt") as handle:

    for line in handle:

        if line.startswith("#"):
            continue

        fields = line.rstrip("\n").split("\t")

        if len(fields) < 9:
            continue

        feature = fields[2]

        # Only use gene-level annotation records
        if feature != "gene":
            continue

        attributes = fields[8]

        gene_id_match = re.search(
            r'gene_id "([^"]+)"', attributes
        )

        gene_name_match = re.search(
            r'gene_name "([^"]+)"', attributes
        )

        if gene_id_match and gene_name_match:

            ensembl_id = gene_id_match.group(1)
            gene_symbol = gene_name_match.group(1)

            # Remove Ensembl version suffix
            ensembl_id = re.sub(
                r"\.\d+$", "", ensembl_id
            )

            gene_mapping[ensembl_id] = gene_symbol


print("Genes in GENCODE mapping:", len(gene_mapping))


# --------------------------------------------------
# STEP 3: MAP DATASET IDS TO GENE SYMBOLS
# --------------------------------------------------

print("\nMapping dataset genes...")

mapped_symbols = [
    gene_mapping.get(gene_id, None)
    for gene_id in dataset_ids_clean
]

mapping_df = pd.DataFrame({
    "ensembl_id_original": dataset_ids,
    "ensembl_id_clean": dataset_ids_clean,
    "gene_symbol": mapped_symbols
})

mapping_df["mapping_status"] = mapping_df[
    "gene_symbol"
].notna().map({
    True: "Mapped",
    False: "Unmapped"
})


# --------------------------------------------------
# STEP 4: SAVE COMPLETE MAPPING
# --------------------------------------------------

mapping_file = output_dir / "paclitaxel_gene_mapping.csv"

mapping_df.to_csv(mapping_file, index=False)

mapped_count = mapping_df["gene_symbol"].notna().sum()
unmapped_count = mapping_df["gene_symbol"].isna().sum()

print("\nMAPPING SUMMARY")
print("------------------------------")
print("Total dataset genes:", len(mapping_df))
print("Mapped genes:", mapped_count)
print("Unmapped genes:", unmapped_count)
print(
    "Mapping percentage:",
    round(mapped_count / len(mapping_df) * 100, 2),
    "%"
)


# --------------------------------------------------
# STEP 5: CHECK TARGET GENES
# --------------------------------------------------

print("\nTARGET GENE AVAILABILITY")
print("------------------------------")

target_results = mapping_df[
    mapping_df["gene_symbol"].isin(target_genes)
].copy()

for gene in target_genes:

    matches = target_results[
        target_results["gene_symbol"] == gene
    ]

    if len(matches) > 0:
        print(
            gene,
            "FOUND | Ensembl:",
            ", ".join(matches["ensembl_id_clean"].tolist())
        )
    else:
        print(gene, "NOT FOUND")


target_file = output_dir / "paclitaxel_target_gene_availability.csv"

target_results.to_csv(target_file, index=False)


# --------------------------------------------------
# STEP 6: CHECK DUPLICATE GENE SYMBOLS
# --------------------------------------------------

mapped_df = mapping_df.dropna(
    subset=["gene_symbol"]
).copy()

duplicate_symbols = mapped_df[
    mapped_df.duplicated("gene_symbol", keep=False)
].sort_values("gene_symbol")

duplicate_file = output_dir / "duplicate_gene_symbols.csv"

duplicate_symbols.to_csv(duplicate_file, index=False)

print("\nDuplicate gene symbols:", len(duplicate_symbols))


# --------------------------------------------------
# STEP 7: FINAL SUMMARY
# --------------------------------------------------

print("\nFILES SAVED")
print("------------------------------")
print(mapping_file)
print(target_file)
print(duplicate_file)

print("\nGene mapping completed successfully!")
