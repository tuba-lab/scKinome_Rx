
from pathlib import Path

import scanpy as sc
import pandas as pd


# ==================================================
# 1. PROJECT PATHS
# ==================================================

# Run this script from the project root:
# C:\Users\SAMSUNG\Desktop\scKinome_Rx

PROJECT_DIR = Path.cwd()

INPUT_FILE = (
    PROJECT_DIR / "data" / "GSE163836_normalized.h5ad"
)

RESULTS_DIR = PROJECT_DIR / "results"

RESULTS_DIR.mkdir(parents=True, exist_ok=True)

CELL_SCORES_FILE = (
    RESULTS_DIR / "GSE163836_pilot_program_scores.csv"
)

GROUP_SUMMARY_FILE = (
    RESULTS_DIR / "GSE163836_pilot_program_summary.csv"
)

COVERAGE_FILE = (
    RESULTS_DIR / "GSE163836_program_gene_coverage.csv"
)


# ==================================================
# 2. CHECK THE INPUT FILE
# ==================================================

print("=" * 60)
print("scKinome-Rx: Pilot Gene-Program Scoring")
print("=" * 60)

print("\nProject directory:")
print(PROJECT_DIR)

print("\nInput dataset:")
print(INPUT_FILE)

if not INPUT_FILE.exists():
    raise FileNotFoundError(
        f"\nDataset not found:\n{INPUT_FILE}\n"
        "Check that you are running the program from "
        "the scKinome_Rx project root."
    )


# ==================================================
# 3. DEFINE PILOT GENE PROGRAMS
# ==================================================

gene_programs = {
    "PI3K_AKT_mTOR": [
        "PIK3CA", "PIK3CB", "PIK3R1", "PIK3R2",
        "PIK3R3", "AKT1", "AKT2", "AKT3", "MTOR",
        "RPTOR", "RPS6KB1", "RPS6KB2", "EIF4EBP1",
        "TSC1", "TSC2"
    ],

    "MAPK_signalling": [
        "KRAS", "NRAS", "BRAF", "RAF1", "MAP2K1",
        "MAP2K2", "MAPK1", "MAPK3", "MAPK8",
        "MAPK9", "MAPK14", "DUSP1", "DUSP4",
        "DUSP6", "JUN", "FOS", "ELK1"
    ],

    "Cell_cycle": [
        "CDK1", "CDK2", "CDK4", "CDK6", "CCNA2",
        "CCNB1", "CCND1", "CCNE1", "MKI67", "PCNA",
        "E2F1", "E2F2", "RB1", "CDKN1A", "CDKN1B"
    ],

    "Apoptosis": [
        "BAX", "BAK1", "BCL2", "BCL2L1", "MCL1",
        "CASP3", "CASP7", "CASP8", "CASP9", "APAF1",
        "BBC3", "PMAIP1", "BID", "FAS", "TNFRSF10B"
    ]
}


# ==================================================
# 4. LOAD THE DATASET
# ==================================================

print("\nLoading normalized AnnData file...")
print("This may take a little time because the file is large.")

adata = sc.read_h5ad(INPUT_FILE)

print("\nDataset loaded successfully!")
print("Number of cells:", adata.n_obs)
print("Number of genes:", adata.n_vars)

print("\nMetadata columns:")
print(list(adata.obs.columns))

print("\nFirst few gene names:")
print(list(adata.var_names[:10]))


# ==================================================
# 5. MATCH GENES TO THE DATASET
# ==================================================

# Match symbols without changing the original var_names.
# This works if the dataset contains gene symbols.
# Ensembl IDs will require a separate gene-ID mapping.

gene_name_lookup = {}

for gene in adata.var_names:
    gene_upper = str(gene).upper()

    # Keep the first matching name if duplicates exist.
    if gene_upper not in gene_name_lookup:
        gene_name_lookup[gene_upper] = str(gene)


usable_programs = {}
coverage_records = []

print("\n" + "=" * 60)
print("GENE-MATCHING RESULTS")
print("=" * 60)

for program_name, requested_genes in gene_programs.items():

    matched_genes = [
        gene_name_lookup[gene.upper()]
        for gene in requested_genes
        if gene.upper() in gene_name_lookup
    ]

    missing_genes = [
        gene
        for gene in requested_genes
        if gene.upper() not in gene_name_lookup
    ]

    coverage_records.append({
        "program": program_name,
        "requested_genes": len(requested_genes),
        "matched_genes": len(matched_genes),
        "missing_genes": ", ".join(missing_genes),
        "matched_gene_names": ", ".join(matched_genes)
    })

    print(f"\nProgram: {program_name}")
    print(
        f"Matched genes: {len(matched_genes)} "
        f"out of {len(requested_genes)}"
    )
    print("Matched:", matched_genes)

    if missing_genes:
        print("Missing:", missing_genes)

    # Do not calculate a score from fewer than 3 genes.
    if len(matched_genes) >= 3:
        usable_programs[program_name] = matched_genes


coverage_df = pd.DataFrame(coverage_records)
coverage_df.to_csv(COVERAGE_FILE, index=False)

print("\nGene coverage saved to:")
print(COVERAGE_FILE)

if not usable_programs:
    raise ValueError(
        "\nNo program has at least three matched genes. "
        "Check whether var_names contain gene symbols "
        "or Ensembl IDs before continuing."
    )


# ==================================================
# 6. CALCULATE PER-CELL PROGRAM SCORES
# ==================================================

print("\n" + "=" * 60)
print("CALCULATING PROGRAM SCORES")
print("=" * 60)

for program_name, matched_genes in usable_programs.items():

    score_column = f"score_{program_name}"

    print(f"\nScoring {program_name}...")

    sc.tl.score_genes(
        adata,
        gene_list=matched_genes,
        score_name=score_column,
        use_raw=False,
        random_state=42
    )

    print("Completed:", score_column)


# ==================================================
# 7. SAVE PER-CELL SCORES AND METADATA
# ==================================================

cell_metadata = adata.obs.copy()

# Preserve each cell's ID as a separate column.
cell_metadata.insert(
    0,
    "cell_id",
    cell_metadata.index.astype(str)
)

score_columns = [
    f"score_{program_name}"
    for program_name in usable_programs
]

cell_metadata.to_csv(CELL_SCORES_FILE, index=False)

print("\nPer-cell scores saved to:")
print(CELL_SCORES_FILE)


# ==================================================
# 8. FIND THE GROUPING COLUMN
# ==================================================

# The original dataset may use any of these names.
possible_group_columns = [
    "cell_group",
    "cell_groups",
    "group",
    "cell_type",
    "orig.ident",
    "sample",
    "condition"
]

group_column = None

for column in possible_group_columns:
    if column in cell_metadata.columns:
        group_column = column
        break


# ==================================================
# 9. SUMMARIZE SCORES BY GROUP
# ==================================================

if group_column is not None:

    print("\nGrouping column found:", group_column)

    summary_input = cell_metadata.copy()

    summary_input[group_column] = (
        summary_input[group_column]
        .fillna("Unknown")
        .astype(str)
    )

    summary = (
        summary_input
        .groupby(group_column, observed=True)[score_columns]
        .agg(["mean", "median", "std", "count"])
    )

    summary.columns = [
        f"{program}_{statistic}"
        for program, statistic in summary.columns
    ]

    summary = summary.reset_index()

    summary.to_csv(GROUP_SUMMARY_FILE, index=False)

    print("\nGroup summary saved to:")
    print(GROUP_SUMMARY_FILE)

    print("\nGROUP SUMMARY:")
    print(summary.to_string(index=False))

else:

    print("\nWARNING: No recognized grouping column was found.")
    print("Per-cell scores have been saved successfully.")
    print("Available metadata columns:")
    print(list(cell_metadata.columns))
    print(
        "We need to identify the correct group column "
        "before calculating the group summary."
    )


# ==================================================
# 10. FINAL OUTPUT
# ==================================================

print("\n" + "=" * 60)
print("PROGRAM COMPLETED")
print("=" * 60)

print("\nGenerated files:")

print("1. Gene coverage:")
print(COVERAGE_FILE)

print("\n2. Per-cell program scores:")
print(CELL_SCORES_FILE)

if group_column is not None:
    print("\n3. Group summary:")
    print(GROUP_SUMMARY_FILE)

print("\nInterpretation reminder:")
print(
    "These are exploratory transcriptional gene-program scores. "
    "They are not direct measurements of kinase activity."
)
