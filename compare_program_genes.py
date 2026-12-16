
from pathlib import Path

import scanpy as sc
import pandas as pd


# ==========================================
# 1. PROJECT PATHS
# ==========================================

PROJECT_DIR = Path.cwd()

INPUT_FILE = (
    PROJECT_DIR / "data" / "GSE163836_normalized.h5ad"
)

RESULTS_DIR = PROJECT_DIR / "results"
RESULTS_DIR.mkdir(parents=True, exist_ok=True)

OUTPUT_FILE = (
    RESULTS_DIR / "MAPK_CellCycle_gene_comparison.csv"
)


# ==========================================
# 2. LOAD DATASET
# ==========================================

print("Loading GSE163836 normalized dataset...")

if not INPUT_FILE.exists():
    raise FileNotFoundError(
        f"Dataset not found: {INPUT_FILE}\n"
        "Run this script from the scKinome_Rx project folder."
    )

adata = sc.read_h5ad(INPUT_FILE)

print("Dataset loaded:", adata.shape)
print("Available groups:", adata.obs["group"].value_counts().to_dict())


# ==========================================
# 3. SELECT PARENTAL AND RESISTANT CELLS
# ==========================================

groups_to_compare = ["FCIBC02", "FCIBC02PR"]

adata = adata[
    adata.obs["group"].isin(groups_to_compare)
].copy()

print("\nCells selected:", adata.n_obs)
print(adata.obs["group"].value_counts())


# ==========================================
# 4. DEFINE GENES TO INVESTIGATE
# ==========================================

gene_programs = {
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
    ]
}


# ==========================================
# 5. MATCH GENES
# ==========================================

gene_lookup = {}

for gene in adata.var_names:
    gene_lookup.setdefault(str(gene).upper(), str(gene))

matched_programs = {}

for program, genes in gene_programs.items():
    matched = [
        gene_lookup[g.upper()]
        for g in genes
        if g.upper() in gene_lookup
    ]

    matched_programs[program] = matched

    missing = [
        g for g in genes
        if g.upper() not in gene_lookup
    ]

    print(f"\n{program}: {len(matched)}/{len(genes)} genes matched")
    print("Matched genes:", matched)

    if missing:
        print("Missing genes:", missing)


# ==========================================
# 6. CALCULATE DESCRIPTIVE EXPRESSION
# ==========================================

records = []

for program, genes in matched_programs.items():

    for gene in genes:

        gene_index = adata.var_names.get_loc(gene)

        # Retrieve normalized log1p expression.
        # Calculate each group's mean and detection fraction.
        expression = adata[:, gene_index].X

        if hasattr(expression, "toarray"):
            expression = expression.toarray()

        expression = expression.ravel()

        temp = pd.DataFrame({
            "group": adata.obs["group"].astype(str).to_numpy(),
            "expression": expression
        })

        parental = temp.loc[
            temp["group"] == "FCIBC02", "expression"
        ]

        resistant = temp.loc[
            temp["group"] == "FCIBC02PR", "expression"
        ]

        parental_mean = parental.mean()
        resistant_mean = resistant.mean()

        parental_detected = (parental > 0).mean()
        resistant_detected = (resistant > 0).mean()

        records.append({
            "program": program,
            "gene": gene,
            "parental_mean_expression": parental_mean,
            "resistant_mean_expression": resistant_mean,
            "mean_difference_resistant_minus_parental": (
                resistant_mean - parental_mean
            ),
            "parental_detection_fraction": parental_detected,
            "resistant_detection_fraction": resistant_detected,
            "detection_fraction_difference": (
                resistant_detected - parental_detected
            ),
            "parental_cell_count": len(parental),
            "resistant_cell_count": len(resistant)
        })


# ==========================================
# 7. SAVE AND DISPLAY RESULTS
# ==========================================

results = pd.DataFrame(records)

results = results.sort_values(
    ["program", "mean_difference_resistant_minus_parental"],
    ascending=[True, False]
)

results.to_csv(OUTPUT_FILE, index=False)

print("\n" + "=" * 60)
print("GENE COMPARISON COMPLETED")
print("=" * 60)

print("\nResults saved to:")
print(OUTPUT_FILE)

for program in matched_programs:

    print(f"\nTop genes for {program}:")

    subset = results[results["program"] == program]

    print(
        subset[
            [
                "gene",
                "parental_mean_expression",
                "resistant_mean_expression",
                "mean_difference_resistant_minus_parental",
                "detection_fraction_difference"
            ]
        ].head(10).to_string(index=False)
    )

print(
    "\nImportant: These are descriptive, cell-level comparisons. "
    "They do not establish statistical significance or causality. "
    "Independent biological replication has not been established."
)
