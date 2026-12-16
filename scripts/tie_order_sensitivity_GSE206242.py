
from pathlib import Path

import numpy as np
import pandas as pd
import gseapy as gp


# ============================================================
# 1. PROJECT PATHS
# ============================================================

BASE_DIR = Path(__file__).resolve().parent.parent

RANKED_FILE = (
    BASE_DIR
    / "results"
    / "ranked_gsea_GSE206242"
    / "GSE206242_complete_ranked_genes.csv"
)

GMT_DIR = BASE_DIR / "results" / "ranked_gsea_GSE206242"

OUTPUT_DIR = (
    BASE_DIR
    / "results"
    / "ranked_gsea_GSE206242"
    / "tie_sensitivity"
)

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)


# ============================================================
# 2. ANALYSIS SETTINGS
# ============================================================

GENE_LIBRARIES = [
    "Reactome_2022",
    "MSigDB_Hallmark_2020",
    "GO_Biological_Process_2023"
]

TIE_SEEDS = [101, 202, 303, 404, 505]

MIN_GENE_SET_SIZE = 15
MAX_GENE_SET_SIZE = 500

PERMUTATIONS = 1000

# Keep the original GSEA permutation seed fixed.
GSEA_SEED = 42

THREADS = 4


# ============================================================
# 3. LOAD AND VALIDATE RANKED GENES
# ============================================================

print("\nLoading ranked gene list...")

ranked_original = pd.read_csv(RANKED_FILE)

required_columns = {"Gene", "Score"}

if not required_columns.issubset(ranked_original.columns):
    raise ValueError(
        f"Required columns missing. Found: "
        f"{ranked_original.columns.tolist()}"
    )

ranked_original = ranked_original[["Gene", "Score"]].copy()

ranked_original["Gene"] = (
    ranked_original["Gene"].astype(str).str.strip()
)

ranked_original["Score"] = pd.to_numeric(
    ranked_original["Score"],
    errors="coerce"
)

ranked_original = ranked_original.dropna(
    subset=["Gene", "Score"]
)

ranked_original = ranked_original[
    ranked_original["Gene"] != ""
]

if ranked_original["Gene"].duplicated().any():
    raise ValueError(
        "Duplicate gene symbols found in ranked input. "
        "Resolve duplicates before running sensitivity analysis."
    )

print("Total genes:", len(ranked_original))
print("Unique scores:", ranked_original["Score"].nunique())
print(
    "Genes involved in ties:",
    ranked_original["Score"].duplicated(keep=False).sum()
)


# ============================================================
# 4. CHECK ORIGINAL GMT FILES
# ============================================================

for library in GENE_LIBRARIES:

    gmt_file = GMT_DIR / f"{library}.gmt"

    if not gmt_file.exists():
        raise FileNotFoundError(
            f"Missing GMT file: {gmt_file}"
        )

    print("Found:", gmt_file.name)


# ============================================================
# 5. RUN GSEA WITH DIFFERENT TIE ORDERINGS
# ============================================================

all_results = []

for tie_seed in TIE_SEEDS:

    print("\n" + "=" * 70)
    print("TIE-ORDER SEED:", tie_seed)
    print("=" * 70)

    rng = np.random.default_rng(tie_seed)

    ranked = ranked_original.copy()

    # Randomize only the ordering within identical scores.
    # Actual Wald statistics remain unchanged.
    ranked["_tie_order"] = rng.random(len(ranked))

    ranked = ranked.sort_values(
        by=["Score", "_tie_order"],
        ascending=[False, True],
        kind="mergesort"
    )

    ranked = ranked[["Gene", "Score"]].reset_index(drop=True)

    # Save the exact ranking used for this run.
    ranking_dir = OUTPUT_DIR / "ranked_lists"
    ranking_dir.mkdir(parents=True, exist_ok=True)

    ranked.to_csv(
        ranking_dir / f"tie_order_seed_{tie_seed}.csv",
        index=False
    )

    for library in GENE_LIBRARIES:

        print("\nRunning:", library)

        gmt_file = GMT_DIR / f"{library}.gmt"

        run_dir = (
            OUTPUT_DIR
            / f"tie_seed_{tie_seed}"
            / library
        )

        run_dir.mkdir(parents=True, exist_ok=True)

        try:

            result = gp.prerank(
                rnk=ranked,
                gene_sets=str(gmt_file),
                outdir=str(run_dir),
                min_size=MIN_GENE_SET_SIZE,
                max_size=MAX_GENE_SET_SIZE,
                permutation_num=PERMUTATIONS,
                seed=GSEA_SEED,
                threads=THREADS,
                verbose=True,
                no_plot=True
            )

            results_df = result.res2d.copy()

            results_df["Tie_Seed"] = tie_seed
            results_df["Gene_Set_Library"] = library

            results_df.to_csv(
                run_dir / "gsea_results.csv",
                index=False
            )

            all_results.append(results_df)

            print(
                "Completed:",
                library,
                "| Pathways:",
                len(results_df)
            )

        except Exception as error:

            print(
                "ERROR:",
                library,
                "| Tie seed:",
                tie_seed,
                "|",
                str(error)
            )


# ============================================================
# 6. COMBINE ALL GSEA RESULTS
# ============================================================

if not all_results:
    raise RuntimeError(
        "No GSEA runs completed successfully."
    )

combined = pd.concat(
    all_results,
    ignore_index=True
)

combined.to_csv(
    OUTPUT_DIR / "all_sensitivity_results.csv",
    index=False
)

print("\nCombined results saved.")


# ============================================================
# 7. PREPARE PATHWAY STABILITY SUMMARY
# ============================================================

required_result_columns = [
    "Term",
    "NES",
    "FDR q-val",
    "Tie_Seed",
    "Gene_Set_Library"
]

missing = [
    column
    for column in required_result_columns
    if column not in combined.columns
]

if missing:
    raise ValueError(
        f"Missing GSEA result columns: {missing}"
    )

combined["NES"] = pd.to_numeric(
    combined["NES"],
    errors="coerce"
)

combined["FDR q-val"] = pd.to_numeric(
    combined["FDR q-val"],
    errors="coerce"
)

valid = combined.dropna(
    subset=["NES", "FDR q-val"]
).copy()

valid["Significant"] = (
    valid["FDR q-val"] < 0.05
)

summary = (
    valid.groupby(
        ["Gene_Set_Library", "Term"],
        as_index=False
    )
    .agg(
        Runs_Present=("NES", "count"),
        Significant_Runs=("Significant", "sum"),
        Mean_NES=("NES", "mean"),
        SD_NES=("NES", "std"),
        Minimum_NES=("NES", "min"),
        Maximum_NES=("NES", "max"),
        Mean_FDR=("FDR q-val", "mean"),
        Minimum_FDR=("FDR q-val", "min"),
        Maximum_FDR=("FDR q-val", "max")
    )
)

summary["Significant_Run_Percentage"] = (
    summary["Significant_Runs"]
    / len(TIE_SEEDS)
    * 100
)

summary["Consistently_Significant"] = (
    summary["Significant_Runs"] == len(TIE_SEEDS)
)

summary["Direction_Consistent"] = (
    (summary["Minimum_NES"] > 0)
    | (summary["Maximum_NES"] < 0)
)

summary = summary.sort_values(
    by=[
        "Gene_Set_Library",
        "Significant_Runs",
        "Mean_NES"
    ],
    ascending=[True, False, False]
)

summary.to_csv(
    OUTPUT_DIR / "pathway_stability_summary.csv",
    index=False
)


# ============================================================
# 8. FILTER MITOCHONDRIAL / OXPHOS PATHWAYS
# ============================================================

keywords = [
    "mitochond",
    "oxidative phosphorylation",
    "respiratory electron transport",
    "electron transport chain",
    "ATP synthesis",
    "TCA cycle",
    "citric acid cycle",
    "respiratory chain"
]

pattern = "|".join(keywords)

mitochondrial_summary = summary[
    summary["Term"].str.contains(
        pattern,
        case=False,
        regex=True,
        na=False
    )
].copy()

mitochondrial_summary.to_csv(
    OUTPUT_DIR / "mitochondrial_pathway_stability.csv",
    index=False
)


# ============================================================
# 9. FINAL REPORT
# ============================================================

print("\n" + "=" * 70)
print("TIE-ORDER SENSITIVITY ANALYSIS COMPLETED")
print("=" * 70)

print("\nSuccessful GSEA runs:", len(all_results))

print(
    "\nPathways significant in all five runs:",
    int(summary["Consistently_Significant"].sum())
)

print(
    "\nMitochondrial/OXPHOS pathways identified:",
    len(mitochondrial_summary)
)

print("\nTop mitochondrial/OXPHOS stability results:")

if not mitochondrial_summary.empty:

    display_columns = [
        "Gene_Set_Library",
        "Term",
        "Significant_Runs",
        "Mean_NES",
        "SD_NES",
        "Mean_FDR"
    ]

    print(
        mitochondrial_summary[
            display_columns
        ].head(20).to_string(index=False)
    )

print("\nOutput directory:")
print(OUTPUT_DIR)

print("\nAnalysis finished successfully.")
