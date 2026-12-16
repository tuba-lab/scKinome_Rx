
# ==============================================================
# PROJECT: scKinome_Rx
# ANALYSIS: Ranked Gene Set Enrichment Analysis (GSEA)
# DATASET: GSE206242
# CONTRAST: Paclitaxel-resistant vs parental SUM159
#
# Positive NES = enrichment towards resistant cells
# Negative NES = enrichment towards parental cells
# Ranking metric = DESeq2 Wald statistic
# ==============================================================

from pathlib import Path
import sys
import re
import pandas as pd
import numpy as np
import gseapy as gp


# ==============================================================
# 1. PROJECT PATHS
# ==============================================================

BASE_DIR = Path(__file__).resolve().parent.parent

INPUT_FILE = (
    BASE_DIR
    / "results"
    / "GSE206242_DESeq2"
    / "GSE206242_DESeq2_all_genes.csv"
)

OUTPUT_DIR = (
    BASE_DIR
    / "results"
    / "ranked_gsea_GSE206242"
)

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)


# ==============================================================
# 2. ANALYSIS SETTINGS
# ==============================================================

GENE_COLUMN = "Gene"
RANK_COLUMN = "stat"

GENE_LIBRARIES = [
    "Reactome_2022",
    "MSigDB_Hallmark_2020",
    "GO_Biological_Process_2023"
]

MIN_GENE_SET_SIZE = 15
MAX_GENE_SET_SIZE = 500
PERMUTATIONS = 1000
RANDOM_SEED = 42
THREADS = 4


# ==============================================================
# 3. HELPER FUNCTION
# ==============================================================

def save_csv(dataframe, filename):

    output_path = OUTPUT_DIR / filename

    dataframe.to_csv(
        output_path,
        index=False
    )

    print(f"Saved: {output_path}")


# ==============================================================
# 4. CHECK INPUT FILE
# ==============================================================

print("\n" + "=" * 65)
print("GSE206242 RANKED GSEA ANALYSIS")
print("=" * 65)

print("\nChecking input file...")

if not INPUT_FILE.exists():

    print("\nERROR: Input file not found.")
    print("Expected location:")
    print(INPUT_FILE)

    sys.exit(1)

print("Input file found successfully.")


# ==============================================================
# 5. LOAD DIFFERENTIAL EXPRESSION DATA
# ==============================================================

print("\nLoading differential expression results...")

df = pd.read_csv(INPUT_FILE)

print("Original rows:", len(df))
print("Columns:", list(df.columns))

required_columns = [
    GENE_COLUMN,
    RANK_COLUMN,
    "log2FoldChange"
]

missing_columns = [
    col for col in required_columns
    if col not in df.columns
]

if missing_columns:

    raise ValueError(
        f"Missing required columns: {missing_columns}"
    )


# ==============================================================
# 6. CLEAN DATA
# ==============================================================

print("\nCleaning gene-level data...")

df[GENE_COLUMN] = (
    df[GENE_COLUMN]
    .astype("string")
    .str.strip()
)

df[RANK_COLUMN] = pd.to_numeric(
    df[RANK_COLUMN],
    errors="coerce"
)

df["log2FoldChange"] = pd.to_numeric(
    df["log2FoldChange"],
    errors="coerce"
)

original_count = len(df)

df = df.dropna(
    subset=[GENE_COLUMN, RANK_COLUMN]
).copy()

df = df[
    (df[GENE_COLUMN] != "") &
    (df[GENE_COLUMN].str.lower() != "nan")
].copy()

df = df[
    np.isfinite(df[RANK_COLUMN])
].copy()

print("Rows after cleaning:", len(df))
print("Rows removed:", original_count - len(df))


# ==============================================================
# 7. CHECK DUPLICATE GENE SYMBOLS
# ==============================================================

duplicate_count = df[GENE_COLUMN].duplicated().sum()

print("\nDuplicate gene symbols:", duplicate_count)

if duplicate_count > 0:

    duplicate_genes = df[
        df[GENE_COLUMN].duplicated(keep=False)
    ]

    save_csv(
        duplicate_genes,
        "duplicate_gene_symbols.csv"
    )

    raise ValueError(
        "Duplicate gene symbols detected. "
        "Resolve duplicates before running GSEA."
    )


# ==============================================================
# 8. CREATE COMPLETE RANKED GENE LIST
# ==============================================================

print("\nCreating ranked gene list...")

ranked = df[
    [GENE_COLUMN, RANK_COLUMN]
].copy()

ranked.columns = [
    "Gene",
    "Score"
]

ranked = ranked.sort_values(
    by="Score",
    ascending=False
)

ranked = ranked.reset_index(drop=True)

if ranked["Score"].nunique() < 2:

    raise ValueError(
        "Insufficient variation in ranking statistics."
    )

save_csv(
    ranked,
    "GSE206242_complete_ranked_genes.csv"
)

print("Total ranked genes:", len(ranked))

print("\nTop 10 positively ranked genes:")
print(ranked.head(10).to_string(index=False))

print("\nTop 10 negatively ranked genes:")
print(
    ranked.tail(10)
    .sort_values("Score")
    .to_string(index=False)
)


# ==============================================================
# 9. SAVE RANKING INFORMATION
# ==============================================================

ranking_summary = pd.DataFrame({
    "Parameter": [
        "Dataset",
        "Contrast",
        "Ranking metric",
        "Total ranked genes",
        "Positive scores",
        "Negative scores",
        "Missing ranking statistics"
    ],

    "Value": [
        "GSE206242",
        "Resistant vs Parental SUM159",
        "DESeq2 Wald statistic",
        len(ranked),
        int((ranked["Score"] > 0).sum()),
        int((ranked["Score"] < 0).sum()),
        int(df[RANK_COLUMN].isna().sum())
    ]
})

save_csv(
    ranking_summary,
    "GSEA_ranking_summary.csv"
)


# ==============================================================
# 10. RUN GSEA
# ==============================================================

all_results = []

successful_libraries = []

for library in GENE_LIBRARIES:

    print("\n" + "=" * 65)
    print("RUNNING GSEA:", library)
    print("=" * 65)

    try:

        print("Downloading gene-set collection...")

        gene_sets = gp.get_library(
            name=library,
            organism="Human"
        )

        if not gene_sets:

            print("No gene sets retrieved. Skipping.")
            continue

        print(
            "Gene sets available:",
            len(gene_sets)
        )

        # Save exact gene sets used

        gmt_path = (
            OUTPUT_DIR / f"{library}.gmt"
        )

        with open(
            gmt_path,
            "w",
            encoding="utf-8"
        ) as file:

            for term, genes in gene_sets.items():

                file.write(
                    term
                    + "\t"
                    + term
                    + "\t"
                    + "\t".join(genes)
                    + "\n"
                )

        library_output = (
            OUTPUT_DIR / library
        )

        library_output.mkdir(
            parents=True,
            exist_ok=True
        )

        print("Starting preranked enrichment...")

        result = gp.prerank(
            rnk=ranked,
            gene_sets=gene_sets,
            outdir=str(library_output),
            min_size=MIN_GENE_SET_SIZE,
            max_size=MAX_GENE_SET_SIZE,
            permutation_num=PERMUTATIONS,
            seed=RANDOM_SEED,
            threads=THREADS,
            verbose=True,
            no_plot=False,
            format="png"
        )

        results_df = result.res2d.copy()

        results_df["Gene_Set_Library"] = library

        results_df.to_csv(
            library_output / "full_gsea_results.csv",
            index=False
        )

        all_results.append(results_df)

        successful_libraries.append(library)

        print("\nCompleted:", library)
        print("Pathways tested:", len(results_df))

    except Exception as error:

        print("\nERROR:", library)
        print(str(error))

        continue


# ==============================================================
# 11. COMBINE ALL GSEA RESULTS
# ==============================================================

if len(all_results) == 0:

    raise RuntimeError(
        "No GSEA libraries completed successfully."
    )

combined = pd.concat(
    all_results,
    ignore_index=True
)

save_csv(
    combined,
    "all_gsea_results.csv"
)


# ==============================================================
# 12. EXTRACT MITOCHONDRIAL-RELATED PATHWAYS
# ==============================================================

print("\nExtracting mitochondrial-related pathways...")

keywords = [
    "mitochond",
    "oxidative phosphorylation",
    "respiratory electron transport",
    "tca cycle",
    "tricarboxylic acid",
    "mitochondrial translation",
    "mitochondrial ribosome",
    "mitochondrial biogenesis",
    "atp synthesis",
    "electron transport"
]

pattern = "|".join(
    re.escape(word) for word in keywords
)

mitochondrial_results = combined[
    combined["Term"]
    .astype(str)
    .str.contains(
        pattern,
        case=False,
        regex=True,
        na=False
    )
].copy()

save_csv(
    mitochondrial_results,
    "mitochondrial_related_gsea_results.csv"
)


# ==============================================================
# 13. EXTRACT SIGNIFICANT PATHWAYS
# ==============================================================

if "FDR q-val" in combined.columns:

    combined["FDR q-val"] = pd.to_numeric(
        combined["FDR q-val"],
        errors="coerce"
    )

    significant = combined[
        combined["FDR q-val"] < 0.05
    ].copy()

    save_csv(
        significant,
        "significant_gsea_pathways.csv"
    )

    significant_mito = mitochondrial_results[
        mitochondrial_results["FDR q-val"] < 0.05
    ].copy()

    save_csv(
        significant_mito,
        "significant_mitochondrial_pathways.csv"
    )

else:

    print(
        "WARNING: FDR q-val column not found."
    )


# ==============================================================
# 14. FINAL SUMMARY
# ==============================================================

print("\n" + "=" * 65)
print("FINAL GSEA ANALYSIS SUMMARY")
print("=" * 65)

print("Dataset: GSE206242")
print("Contrast: Resistant vs Parental SUM159")

print(
    "Total ranked genes:",
    len(ranked)
)

print(
    "Successful gene-set libraries:",
    len(successful_libraries)
)

print(
    "Total pathways analysed:",
    len(combined)
)

print(
    "Mitochondrial-related pathways:",
    len(mitochondrial_results)
)

if "FDR q-val" in mitochondrial_results.columns:

    significant_mito = mitochondrial_results[
        mitochondrial_results["FDR q-val"] < 0.05
    ]

    print(
        "Significant mitochondrial pathways:",
        len(significant_mito)
    )

    if len(significant_mito) > 0:

        print("\nSignificant mitochondrial findings:")

        columns = [
            "Term",
            "NES",
            "FDR q-val"
        ]

        print(
            significant_mito[columns]
            .to_string(index=False)
        )

print("\nSuccessful libraries:")

for library in successful_libraries:
    print("-", library)

print("\nOutput directory:")
print(OUTPUT_DIR)

print("\nRANKED GSEA ANALYSIS COMPLETED.")
