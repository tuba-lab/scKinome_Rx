
from pathlib import Path
import warnings
import pandas as pd
import gseapy as gp

warnings.filterwarnings("ignore")

# =====================================================
# 1. PATHS AND SETTINGS
# =====================================================

ROOT = Path.cwd()

RESULTS = ROOT / "results"

INPUT = RESULTS / "FCIBC02_differential_expression.csv"

OUT = RESULTS / "GSEA_FCIBC02"

OUT.mkdir(parents=True, exist_ok=True)

PERMUTATIONS = 1000
RANDOM_STATE = 42

print("=" * 65)
print("       FCIBC02 PACLITAXEL RESISTANCE - GSEA ANALYSIS")
print("=" * 65)


# =====================================================
# 2. LOAD DIFFERENTIAL EXPRESSION RESULTS
# =====================================================

print("\n[1/5] Loading differential expression results...")

if not INPUT.exists():
    raise FileNotFoundError(
        f"Input file not found: {INPUT}"
    )

df = pd.read_csv(INPUT)

required_columns = [
    "Gene",
    "Test_statistic",
    "Log2FC",
    "P_value",
    "FDR"
]

missing = [
    col for col in required_columns
    if col not in df.columns
]

if missing:
    raise ValueError(
        f"Missing required columns: {missing}"
    )

df = df[required_columns].copy()

df["Gene"] = df["Gene"].astype(str).str.strip()

for col in [
    "Test_statistic",
    "Log2FC",
    "P_value",
    "FDR"
]:
    df[col] = pd.to_numeric(
        df[col],
        errors="coerce"
    )

df = df.dropna(
    subset=["Gene", "Test_statistic"]
)

df = df[df["Gene"] != ""]

# Remove invalid infinite values
df = df[
    df["Test_statistic"].map(
        lambda x: pd.notna(x) and abs(x) != float("inf")
    )
]

# Keep one entry per gene
df = (
    df.sort_values(
        "Test_statistic",
        ascending=False
    )
    .drop_duplicates(
        subset="Gene",
        keep="first"
    )
)

print("Total unique genes:", len(df))


# =====================================================
# 3. CREATE RANKED GENE LIST
# =====================================================

print("\n[2/5] Preparing ranked gene list...")

# Scanpy Wilcoxon signed statistic:
# Positive = higher in resistant FCIBC02PR
# Negative = higher in parental FCIBC02

df["Rank_score"] = df["Test_statistic"]

ranked = (
    df[["Gene", "Rank_score"]]
    .sort_values(
        "Rank_score",
        ascending=False
    )
    .reset_index(drop=True)
)

# Save ranked genes
ranked_file = OUT / "FCIBC02_GSEA_ranked_genes.csv"

ranked.to_csv(
    ranked_file,
    index=False
)

duplicate_percentage = (
    ranked["Rank_score"].duplicated().mean() * 100
)

print("Genes in ranked list:", len(ranked))
print(
    "Unique ranking scores:",
    ranked["Rank_score"].nunique()
)

print(
    "Percentage of tied scores:",
    round(duplicate_percentage, 2),
    "%"
)

print("\nTop 10 resistant-associated genes:")

print(
    ranked.head(10).to_string(index=False)
)

print("\nTop 10 parental-associated genes:")

print(
    ranked.tail(10)
    .sort_values("Rank_score")
    .to_string(index=False)
)


# =====================================================
# 4. DEFINE PATHWAY COLLECTIONS
# =====================================================

print("\n[3/5] Defining pathway collections...")

collections = {
    "Hallmark": "MSigDB_Hallmark_2020",
    "KEGG": "KEGG_2021_Human",
    "Reactome": "Reactome_2022"
}

all_results = []


# =====================================================
# 5. RUN PRE-RANKED GSEA
# =====================================================

print("\n[4/5] Running GSEA...")

for label, gene_set in collections.items():

    print("\n" + "=" * 60)
    print(f"RUNNING {label} ENRICHMENT")
    print("=" * 60)

    try:

        result = gp.prerank(
            rnk=ranked,
            gene_sets=gene_set,
            min_size=10,
            max_size=500,
            permutation_num=PERMUTATIONS,
            outdir=None,
            no_plot=True,
            seed=RANDOM_STATE,
            threads=4,
            verbose=True
        )

        res = result.res2d.copy()

        if res.empty:

            print(
                f"No enrichment results for {label}."
            )

            continue

        # Add collection information
        res["Collection"] = label

        # Save individual collection results
        output_file = (
            OUT /
            f"FCIBC02_GSEA_{label}.csv"
        )

        res.to_csv(
            output_file,
            index=False
        )

        all_results.append(res)

        # Display top pathways
        display_columns = [
            col for col in [
                "Term",
                "ES",
                "NES",
                "NOM p-val",
                "FDR q-val",
                "Lead_genes"
            ]
            if col in res.columns
        ]

        print("\nTop 15 pathways:")

        print(
            res[display_columns]
            .head(15)
            .to_string(index=False)
        )

        print(
            f"\nSaved: {output_file}"
        )

    except Exception as error:

        print(
            f"\nERROR during {label} GSEA:"
        )

        print(str(error))

        print(
            "Check internet connection and "
            "gene-set library availability."
        )


# =====================================================
# 6. COMBINE ALL RESULTS
# =====================================================

print("\n[5/5] Combining pathway results...")

if not all_results:

    print(
        "\nNo enrichment results were generated."
    )

else:

    combined = pd.concat(
        all_results,
        ignore_index=True
    )

    combined_file = (
        OUT /
        "FCIBC02_GSEA_ALL_PATHWAYS.csv"
    )

    combined.to_csv(
        combined_file,
        index=False
    )

    print(
        "\nTotal pathways analysed:",
        len(combined)
    )

    # Convert FDR to numeric
    if "FDR q-val" in combined.columns:

        combined["FDR q-val"] = pd.to_numeric(
            combined["FDR q-val"],
            errors="coerce"
        )

        significant = combined[
            combined["FDR q-val"] < 0.05
        ].copy()

        significant_file = (
            OUT /
            "FCIBC02_GSEA_SIGNIFICANT.csv"
        )

        significant.to_csv(
            significant_file,
            index=False
        )

        print(
            "\nSignificant pathways (FDR < 0.05):",
            len(significant)
        )

        if not significant.empty:

            cols = [
                col for col in [
                    "Collection",
                    "Term",
                    "NES",
                    "NOM p-val",
                    "FDR q-val"
                ]
                if col in significant.columns
            ]

            significant = significant.sort_values(
                "FDR q-val"
            )

            print(
                "\nTOP SIGNIFICANT PATHWAYS:"
            )

            print(
                significant[cols]
                .head(30)
                .to_string(index=False)
            )

    # =================================================
    # 7. SEPARATE UPREGULATED AND DOWNREGULATED PATHWAYS
    # =================================================

    if "NES" in combined.columns:

        combined["NES"] = pd.to_numeric(
            combined["NES"],
            errors="coerce"
        )

        upregulated = combined[
            combined["NES"] > 0
        ].copy()

        downregulated = combined[
            combined["NES"] < 0
        ].copy()

        upregulated.to_csv(
            OUT / "FCIBC02_GSEA_resistant_enriched.csv",
            index=False
        )

        downregulated.to_csv(
            OUT / "FCIBC02_GSEA_parental_enriched.csv",
            index=False
        )

    print("\n" + "=" * 65)
    print("                 GSEA COMPLETED")
    print("=" * 65)

    print("\nOutput directory:")
    print(OUT)

    print("\nGenerated files:")

    for file in sorted(OUT.glob("*.csv")):

        print(" -", file.name)


print("\nAnalysis finished.")
