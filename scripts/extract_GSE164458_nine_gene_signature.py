from pathlib import Path
import pandas as pd
import numpy as np

# --------------------------------------------------
# PATHS
# --------------------------------------------------

ROOT = Path(__file__).resolve().parents[1]

EXPRESSION_FILE = (
    ROOT / "data" /
    "GSE164458_BrighTNess_RNAseq_log2_Processed_ASTOR.txt"
)

CLINICAL_FILE = (
    ROOT / "results" /
    "GSE164458_frozen_six_gene_expression.csv"
)

OUTPUT_DIR = ROOT / "results" / "GSE164458_Nine_Gene_Analysis"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

# Six existing genes + three additional kinase candidates
EXISTING_GENES = ["CDK4", "DUSP4", "JUN", "CDK6", "DUSP1", "FOS"]
ADDITIONAL_GENES = ["LYN", "MAP3K8", "PLK2"]
ALL_GENES = EXISTING_GENES + ADDITIONAL_GENES

# --------------------------------------------------
# 1. LOAD CLINICAL DATA
# --------------------------------------------------

print("\nLoading clinical dataset...")

clinical = pd.read_csv(CLINICAL_FILE)

clinical["sample_id"] = (
    clinical["sample_id"].astype(str).str.strip()
)

print("Clinical samples:", len(clinical))

# --------------------------------------------------
# 2. LOAD EXPRESSION MATRIX
# --------------------------------------------------

print("\nLoading original expression matrix...")

expression = pd.read_csv(
    EXPRESSION_FILE,
    sep="\t",
    low_memory=False
)

print("Expression matrix shape:", expression.shape)

# First column contains gene symbols
expression["Sample"] = expression["Sample"].astype(str).str.strip()

# --------------------------------------------------
# 3. CHECK ADDITIONAL GENE AVAILABILITY
# --------------------------------------------------

print("\nChecking additional genes...")

available_genes = set(expression["Sample"].str.upper())

availability = []

for gene in ADDITIONAL_GENES:
    found = gene.upper() in available_genes

    availability.append({
        "Gene": gene,
        "Available": found
    })

    print(f"{gene}: {'FOUND' if found else 'NOT FOUND'}")

availability_df = pd.DataFrame(availability)

availability_df.to_csv(
    OUTPUT_DIR / "additional_gene_availability.csv",
    index=False
)

missing_genes = [
    gene for gene in ADDITIONAL_GENES
    if gene.upper() not in available_genes
]

if missing_genes:
    raise ValueError(
        f"These genes were not found: {missing_genes}. "
        "Check gene identifiers before proceeding."
    )

# --------------------------------------------------
# 4. EXTRACT THE THREE ADDITIONAL GENES
# --------------------------------------------------

print("\nExtracting expression values...")

expression["gene_upper"] = expression["Sample"].str.upper()

selected = expression[
    expression["gene_upper"].isin(ADDITIONAL_GENES)
].copy()

# Handle duplicate gene-symbol rows, if any
selected = selected.groupby("gene_upper").mean(numeric_only=True)

selected.index.name = "sample_id"

# Convert genes x patients into patients x genes
additional_expression = selected.T.reset_index()

additional_expression = additional_expression.rename(
    columns={"index": "sample_id"}
)

additional_expression["sample_id"] = (
    additional_expression["sample_id"].astype(str).str.strip()
)

# --------------------------------------------------
# 5. MATCH EXPRESSION TO CLINICAL PATIENTS
# --------------------------------------------------

print("\nMatching patient IDs...")

merged = clinical.merge(
    additional_expression,
    on="sample_id",
    how="left",
    validate="one_to_one"
)

# --------------------------------------------------
# 6. CHECK MATCHING QUALITY
# --------------------------------------------------

print("\nChecking missing expression values...")

for gene in ADDITIONAL_GENES:
    merged[gene] = pd.to_numeric(
        merged[gene],
        errors="coerce"
    )

    print(
        f"{gene}: "
        f"{merged[gene].notna().sum()} / {len(merged)} patients matched"
    )

matched = merged[ADDITIONAL_GENES].notna().all(axis=1).sum()

print("\nPatients with all three additional genes:", matched)

# Save the merged dataset
output_file = OUTPUT_DIR / "GSE164458_nine_gene_expression.csv"

merged.to_csv(output_file, index=False)

# --------------------------------------------------
# 7. GENE EXPRESSION SUMMARY
# --------------------------------------------------

summary = []

for gene in ALL_GENES:
    if gene not in merged.columns:
        continue

    summary.append({
        "Gene": gene,
        "Available_values": merged[gene].notna().sum(),
        "Missing_values": merged[gene].isna().sum(),
        "Mean_expression": merged[gene].mean(),
        "SD_expression": merged[gene].std()
    })

summary_df = pd.DataFrame(summary)

summary_df.to_csv(
    OUTPUT_DIR / "nine_gene_expression_summary.csv",
    index=False
)

# --------------------------------------------------
# 8. FINAL REPORT
# --------------------------------------------------

print("\n" + "=" * 55)
print("GSE164458 NINE-GENE EXTRACTION COMPLETED")
print("=" * 55)

print("Total clinical patients:", len(merged))
print("Patients with all three additional genes:", matched)

print("\nFinal gene list:")
print(ALL_GENES)

print("\nResponse distribution:")
print(merged["pathologic_complete_response"].value_counts())

print("\nOutput files:")
print(output_file)
print(OUTPUT_DIR / "additional_gene_availability.csv")
print(OUTPUT_DIR / "nine_gene_expression_summary.csv")

print("\nNext step: clinical association and treatment-adjusted analysis.")