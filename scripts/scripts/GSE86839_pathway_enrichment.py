
from pathlib import Path
import pandas as pd
import numpy as np
import gseapy as gp

# ============================================================
# 1. PATHS AND SETTINGS
# ============================================================

BASE_DIR = Path(__file__).resolve().parents[2]

RESULTS_DIR = BASE_DIR / "results" / "GSE86839_limma"

OUTPUT_DIR = RESULTS_DIR / "pathway_enrichment_verified"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

ACQUIRED_FILE = RESULTS_DIR / "acquired_vs_naive.csv"
RESIDUAL_FILE = RESULTS_DIR / "residual_vs_naive.csv"

GENE_SET_LIBRARY = "GO_Biological_Process_2025"
FDR_CUTOFF = 0.05

# ============================================================
# 2. LOAD LIMMA RESULTS
# ============================================================

print("\n========== LOADING LIMMA RESULTS ==========\n")

acquired_df = pd.read_csv(ACQUIRED_FILE)
residual_df = pd.read_csv(RESIDUAL_FILE)

print("Acquired-resistant probes:", len(acquired_df))
print("Residual probes:", len(residual_df))

# ============================================================
# 3. CLEAN AND MAP GENE SYMBOLS
# ============================================================

def prepare_gene_results(df, comparison_name):

    required_columns = [
        "ProbeID",
        "GeneSymbol",
        "logFC",
        "adj.P.Val"
    ]

    missing = [
        col for col in required_columns
        if col not in df.columns
    ]

    if missing:
        raise ValueError(
            f"{comparison_name}: missing columns {missing}"
        )

    data = df.copy()

    # Remove missing gene symbols
    data = data.dropna(subset=["GeneSymbol"])

    # Standardise symbols
    data["GeneSymbol"] = (
        data["GeneSymbol"]
        .astype(str)
        .str.strip()
    )

    # Remove empty symbols
    data = data[data["GeneSymbol"] != ""]

    # Exclude ambiguous multi-gene annotations
    # These entries contain multiple symbols separated by |
    data = data[
        ~data["GeneSymbol"].str.contains(r"\|", regex=True)
    ].copy()

    # Remove invalid numerical values
    data["logFC"] = pd.to_numeric(
        data["logFC"], errors="coerce"
    )

    data["adj.P.Val"] = pd.to_numeric(
        data["adj.P.Val"], errors="coerce"
    )

    data = data.dropna(
        subset=["logFC", "adj.P.Val"]
    )

    # Select one representative probe per gene:
    # the probe with the lowest adjusted p-value
    data = data.sort_values(
        "adj.P.Val",
        ascending=True
    )

    gene_results = data.drop_duplicates(
        subset=["GeneSymbol"],
        keep="first"
    ).copy()

    print(f"\n{comparison_name}")
    print("Probes with usable single-gene annotations:", len(data))
    print("Unique genes:", gene_results["GeneSymbol"].nunique())

    return gene_results


acquired_genes = prepare_gene_results(
    acquired_df,
    "Acquired-resistant vs naive"
)

residual_genes = prepare_gene_results(
    residual_df,
    "Residual vs naive"
)

# ============================================================
# 4. CONSTRUCT SHARED TESTED-GENE BACKGROUND
# ============================================================

print("\n========== CONSTRUCTING BACKGROUND ==========\n")

acquired_background = set(
    acquired_genes["GeneSymbol"]
)

residual_background = set(
    residual_genes["GeneSymbol"]
)

# Use genes available in both comparisons
background = sorted(
    acquired_background.intersection(
        residual_background
    )
)

print("Acquired eligible genes:", len(acquired_background))
print("Residual eligible genes:", len(residual_background))
print("Shared background genes:", len(background))

if len(background) == 0:
    raise ValueError("Background gene set is empty.")

# Save background
pd.DataFrame({
    "GeneSymbol": background
}).to_csv(
    OUTPUT_DIR / "background_genes.csv",
    index=False
)

# ============================================================
# 5. PREPARE UPREGULATED AND DOWNREGULATED GENE LISTS
# ============================================================

def prepare_gene_lists(gene_results, comparison_name):

    # Only use genes belonging to the shared background
    data = gene_results[
        gene_results["GeneSymbol"].isin(background)
    ].copy()

    significant = data[
        data["adj.P.Val"] < FDR_CUTOFF
    ].copy()

    upregulated = significant[
        significant["logFC"] > 0
    ]["GeneSymbol"].drop_duplicates().tolist()

    downregulated = significant[
        significant["logFC"] < 0
    ]["GeneSymbol"].drop_duplicates().tolist()

    print(f"\n{comparison_name}")
    print("Significant genes:", len(significant))
    print("Upregulated genes:", len(upregulated))
    print("Downregulated genes:", len(downregulated))

    return upregulated, downregulated


acquired_up, acquired_down = prepare_gene_lists(
    acquired_genes,
    "Acquired-resistant vs naive"
)

residual_up, residual_down = prepare_gene_lists(
    residual_genes,
    "Residual vs naive"
)

gene_lists = {
    "acquired_up": acquired_up,
    "acquired_down": acquired_down,
    "residual_up": residual_up,
    "residual_down": residual_down
}

# ============================================================
# 6. SAVE INPUT GENE LISTS
# ============================================================

print("\n========== SAVING GENE LISTS ==========\n")

for name, genes in gene_lists.items():

    output_file = OUTPUT_DIR / f"{name}_genes.csv"

    pd.DataFrame({
        "GeneSymbol": genes
    }).to_csv(
        output_file,
        index=False
    )

    print(f"Saved {name}: {len(genes)} genes")

# Save representative gene-level results for transparency
acquired_genes.to_csv(
    OUTPUT_DIR / "acquired_gene_level_results.csv",
    index=False
)

residual_genes.to_csv(
    OUTPUT_DIR / "residual_gene_level_results.csv",
    index=False
)

# ============================================================
# 7. RUN GO BIOLOGICAL PROCESS ENRICHMENT
# ============================================================

print("\n========== RUNNING GO ENRICHMENT ==========\n")

all_results = []

for name, genes in gene_lists.items():

    print(f"\nRunning enrichment: {name}")
    print("Input genes:", len(genes))

    if len(genes) == 0:
        print("No significant genes. Skipping.")
        continue

    try:

        enrichment = gp.enrichr(
            gene_list=genes,
            gene_sets=GENE_SET_LIBRARY,
            organism="human",
            background=background,
            outdir=None,
            no_plot=True
        )

        result = enrichment.results.copy()

        if result.empty:
            print("No enrichment results returned.")
            continue

        result["Comparison"] = name

        all_results.append(result)

        # Save all pathways
        result.to_csv(
            OUTPUT_DIR / f"{name}_GO_BP_all_results.csv",
            index=False
        )

        # Filter significant pathways
        significant_results = result[
            result["Adjusted P-value"] < FDR_CUTOFF
        ].copy()

        significant_results.to_csv(
            OUTPUT_DIR / f"{name}_GO_BP_significant.csv",
            index=False
        )

        print("Pathways tested:", len(result))
        print(
            "Significant pathways:",
            len(significant_results)
        )

        if not significant_results.empty:

            print("\nTop five pathways:")

            display_columns = [
                "Term",
                "Adjusted P-value",
                "Combined Score"
            ]

            print(
                significant_results
                .sort_values("Adjusted P-value")
                [display_columns]
                .head(5)
                .to_string(index=False)
            )

    except Exception as error:

        print(f"Error in {name}: {error}")

# ============================================================
# 8. COMBINE ALL ENRICHMENT RESULTS
# ============================================================

if all_results:

    combined_results = pd.concat(
        all_results,
        ignore_index=True
    )

    combined_results.to_csv(
        OUTPUT_DIR / "GSE86839_all_GO_BP_results.csv",
        index=False
    )

    print("\nCombined results saved.")

# ============================================================
# 9. FINAL SUMMARY
# ============================================================

print("\n==============================================")
print("       VERIFIED GO ENRICHMENT COMPLETE")
print("==============================================")

print("\nBackground genes:", len(background))

for name, genes in gene_lists.items():
    print(f"{name}: {len(genes)} genes")

print("\nOutput directory:")
print(OUTPUT_DIR)

print("\nAll available results have been saved.")

