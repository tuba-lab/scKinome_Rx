
from pathlib import Path
import warnings
import pandas as pd
import numpy as np
import gseapy as gp

warnings.filterwarnings("ignore")

# =====================================================
# 1. PATHS AND SETTINGS
# =====================================================

ROOT = Path.cwd()
RESULTS = ROOT / "results"

INPUT = RESULTS / "FCIBC02_differential_expression.csv"

GSEA_DIR = RESULTS / "GSEA_FCIBC02"

OUT = RESULTS / "Kinase_GSEA_FCIBC02"
OUT.mkdir(parents=True, exist_ok=True)

PERMUTATIONS = 1000
RANDOM_STATE = 42

print("=" * 65)
print("       KINASE-SPECIFIC PATHWAY ENRICHMENT")
print("=" * 65)


# =====================================================
# 2. LOAD DIFFERENTIAL EXPRESSION RESULTS
# =====================================================

print("\n[1/5] Loading differential expression data...")

df = pd.read_csv(INPUT)

required = [
    "Gene",
    "Test_statistic",
    "Log2FC",
    "P_value",
    "FDR"
]

missing = [x for x in required if x not in df.columns]

if missing:
    raise ValueError(f"Missing columns: {missing}")

df = df[required].copy()

for col in required[1:]:
    df[col] = pd.to_numeric(df[col], errors="coerce")

df["Gene"] = df["Gene"].astype(str).str.strip()

df = df.replace([np.inf, -np.inf], np.nan)
df = df.dropna(subset=["Gene", "Test_statistic", "Log2FC"])

df = df[df["Gene"] != ""]

df = (
    df.sort_values("Test_statistic", ascending=False)
      .drop_duplicates("Gene")
)

print("Total genes:", len(df))


# =====================================================
# 3. PREPARE RANKED GENE LIST
# =====================================================

print("\n[2/5] Preparing ranked gene list...")

# Positive scores: higher in resistant cells
# Negative scores: higher in parental cells

df["Rank_score"] = df["Test_statistic"]

ranked = df[["Gene", "Rank_score"]].copy()

ranked = ranked.sort_values(
    "Rank_score",
    ascending=False
)

ranked.to_csv(
    OUT / "FCIBC02_kinase_GSEA_ranked_genes.csv",
    index=False
)

print("Ranked genes:", len(ranked))
print(
    "Percentage of tied scores:",
    round(ranked["Rank_score"].duplicated().mean() * 100, 2),
    "%"
)


# =====================================================
# 4. KINASE-RELATED GENE SET COLLECTIONS
# =====================================================

print("\n[3/5] Defining kinase-related collections...")

gene_sets = {
    "GO_Molecular_Function": "GO_Molecular_Function_2023",
    "GO_Biological_Process": "GO_Biological_Process_2023",
    "Reactome": "Reactome_2022",
    "KEGG": "KEGG_2021_Human"
}

# Terms to retain in kinase-focused analysis
kinase_keywords = [
    "kinase",
    "phosphorylation",
    "phosphotransferase",
    "protein serine/threonine",
    "protein tyrosine",
    "MAPK signaling",
    "MAP kinase",
    "CDK",
    "cyclin-dependent",
    "PI3K",
    "AKT",
    "mTOR",
    "JAK-STAT",
    "SRC",
    "EGFR",
    "FGFR",
    "ERBB",
    "RAF",
    "RAS",
    "WNT",
    "cell cycle"
]


def is_kinase_related(term):

    term_lower = str(term).lower()

    return any(
        keyword.lower() in term_lower
        for keyword in kinase_keywords
    )


# =====================================================
# 5. RUN GSEA
# =====================================================

print("\n[4/5] Running kinase-related GSEA...")

all_results = []

for collection, library in gene_sets.items():

    print("\n" + "=" * 60)
    print("COLLECTION:", collection)
    print("=" * 60)

    try:

        result = gp.prerank(
            rnk=ranked,
            gene_sets=library,
            min_size=10,
            max_size=500,
            permutation_num=PERMUTATIONS,
            outdir=None,
            no_plot=True,
            seed=RANDOM_STATE,
            threads=4,
            verbose=False
        )

        res = result.res2d.copy()

        if res.empty:
            print("No results returned.")
            continue

        res["Collection"] = collection

        # Save complete collection
        res.to_csv(
            OUT / f"FCIBC02_{collection}_all.csv",
            index=False
        )

        # Retain kinase-related pathway terms
        kinase_res = res[
            res["Term"].apply(is_kinase_related)
        ].copy()

        kinase_res.to_csv(
            OUT / f"FCIBC02_{collection}_kinase_terms.csv",
            index=False
        )

        all_results.append(kinase_res)

        print(
            "Total pathways:",
            len(res)
        )

        print(
            "Kinase-related pathways:",
            len(kinase_res)
        )

        if not kinase_res.empty:

            columns = [
                c for c in [
                    "Term",
                    "NES",
                    "NOM p-val",
                    "FDR q-val",
                    "Lead_genes"
                ]
                if c in kinase_res.columns
            ]

            print("\nTop kinase-related pathways:")

            print(
                kinase_res[columns]
                .head(15)
                .to_string(index=False)
            )

    except Exception as e:

        print(
            f"ERROR in {collection}: {e}"
        )


# =====================================================
# 6. COMBINE KINASE-RELATED RESULTS
# =====================================================

print("\n[5/5] Combining kinase pathway results...")

if not all_results:

    print("No kinase pathway results generated.")

else:

    combined = pd.concat(
        all_results,
        ignore_index=True
    )

    combined.to_csv(
        OUT / "FCIBC02_ALL_KINASE_PATHWAYS.csv",
        index=False
    )

    if "FDR q-val" in combined.columns:

        combined["FDR q-val"] = pd.to_numeric(
            combined["FDR q-val"],
            errors="coerce"
        )

        significant = combined[
            combined["FDR q-val"] < 0.05
        ].copy()

        significant.to_csv(
            OUT / "FCIBC02_SIGNIFICANT_KINASE_PATHWAYS.csv",
            index=False
        )

        print(
            "\nSignificant kinase-related pathways:",
            len(significant)
        )

        if not significant.empty:

            cols = [
                c for c in [
                    "Collection",
                    "Term",
                    "NES",
                    "FDR q-val",
                    "Lead_genes"
                ]
                if c in significant.columns
            ]

            print("\nSIGNIFICANT KINASE PATHWAYS:")

            print(
                significant[cols]
                .sort_values("FDR q-val")
                .to_string(index=False)
            )

    print("\nOutput directory:", OUT)

    print("\nGenerated files:")

    for file in sorted(OUT.glob("*.csv")):
        print("-", file.name)


print("\nKINASE-SPECIFIC GSEA COMPLETED.")
