
from pathlib import Path
import pandas as pd
import numpy as np
import gseapy as gp
from statsmodels.stats.multitest import multipletests

BASE_DIR = Path(__file__).resolve().parents[2]

RESULTS_DIR = BASE_DIR / "results" / "GSE86839_limma"
OUTPUT_DIR = RESULTS_DIR / "simes_sensitivity"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

FILES = {
    "acquired": RESULTS_DIR / "acquired_vs_naive.csv",
    "residual": RESULTS_DIR / "residual_vs_naive.csv"
}

FDR_CUTOFF = 0.05
GENE_SET_LIBRARY = "GO_Biological_Process_2025"


def prepare_gene_level_results(filepath, comparison):

    df = pd.read_csv(filepath)

    df = df.dropna(
        subset=["GeneSymbol", "logFC", "P.Value"]
    ).copy()

    df["GeneSymbol"] = (
        df["GeneSymbol"].astype(str).str.strip()
    )

    # Exclude ambiguous multi-gene annotations
    df = df[
        (df["GeneSymbol"] != "") &
        (~df["GeneSymbol"].str.contains(r"\|", regex=True))
    ].copy()

    df["logFC"] = pd.to_numeric(
        df["logFC"], errors="coerce"
    )
    df["P.Value"] = pd.to_numeric(
        df["P.Value"], errors="coerce"
    )

    df = df.dropna(subset=["logFC", "P.Value"])
    df = df[
        df["P.Value"].between(0, 1)
    ].copy()

    results = []

    for gene, group in df.groupby("GeneSymbol"):

        pvalues = np.sort(group["P.Value"].to_numpy())
        number_of_probes = len(pvalues)

        # Simes combined p-value
        ranks = np.arange(1, number_of_probes + 1)

        simes_p = np.min(
            number_of_probes * pvalues / ranks
        )

        # Median fold change across probes
        median_logFC = group["logFC"].median()

        results.append({
            "GeneSymbol": gene,
            "median_logFC": median_logFC,
            "Simes_P": min(simes_p, 1),
            "Number_of_probes": number_of_probes
        })

    gene_df = pd.DataFrame(results)

    # Recalculate FDR across genes
    gene_df["Gene_FDR"] = multipletests(
        gene_df["Simes_P"],
        method="fdr_bh"
    )[1]

    gene_df["Direction"] = np.where(
        gene_df["median_logFC"] > 0,
        "Up",
        np.where(
            gene_df["median_logFC"] < 0,
            "Down",
            "Zero"
        )
    )

    gene_df.to_csv(
        OUTPUT_DIR / f"{comparison}_simes_gene_results.csv",
        index=False
    )

    print(f"\n{comparison.upper()}")
    print("Total genes:", len(gene_df))
    print(
        "Significant genes:",
        (gene_df["Gene_FDR"] < FDR_CUTOFF).sum()
    )

    return gene_df


# ------------------------------------------------------------
# 1. Calculate gene-level results
# ------------------------------------------------------------

acquired = prepare_gene_level_results(
    FILES["acquired"], "acquired"
)

residual = prepare_gene_level_results(
    FILES["residual"], "residual"
)

# Shared tested-gene universe
background = sorted(
    set(acquired["GeneSymbol"]) &
    set(residual["GeneSymbol"])
)

pd.DataFrame({
    "GeneSymbol": background
}).to_csv(
    OUTPUT_DIR / "simes_background_genes.csv",
    index=False
)

print("\nShared background:", len(background))


# ------------------------------------------------------------
# 2. Create four significant gene lists
# ------------------------------------------------------------

gene_lists = {}

for name, df in [
    ("acquired", acquired),
    ("residual", residual)
]:

    significant = df[
        (df["Gene_FDR"] < FDR_CUTOFF) &
        (df["median_logFC"] != 0) &
        (df["GeneSymbol"].isin(background))
    ]

    for direction in ["Up", "Down"]:

        genes = significant.loc[
            significant["Direction"] == direction,
            "GeneSymbol"
        ].tolist()

        key = f"{name}_{direction.lower()}"

        gene_lists[key] = genes

        pd.DataFrame({
            "GeneSymbol": genes
        }).to_csv(
            OUTPUT_DIR / f"{key}_genes.csv",
            index=False
        )

        print(f"{key}: {len(genes)} genes")


# ------------------------------------------------------------
# 3. Run GO Biological Process enrichment
# ------------------------------------------------------------

all_results = []

for name, genes in gene_lists.items():

    print(f"\nRunning enrichment: {name}")

    if not genes:
        print("No genes available. Skipping.")
        continue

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
        print("No results returned.")
        continue

    result["Comparison"] = name

    result.to_csv(
        OUTPUT_DIR / f"{name}_GO_BP_all_results.csv",
        index=False
    )

    significant = result[
        result["Adjusted P-value"] < FDR_CUTOFF
    ].copy()

    significant.to_csv(
        OUTPUT_DIR / f"{name}_GO_BP_significant.csv",
        index=False
    )

    all_results.append(result)

    print("Pathways tested:", len(result))
    print("Significant pathways:", len(significant))

    if not significant.empty:

        print("\nTop five pathways:")

        print(
            significant.sort_values("Adjusted P-value")[
                ["Term", "Adjusted P-value", "Combined Score"]
            ].head(5).to_string(index=False)
        )


# ------------------------------------------------------------
# 4. Save combined results
# ------------------------------------------------------------

if all_results:

    combined = pd.concat(
        all_results,
        ignore_index=True
    )

    combined.to_csv(
        OUTPUT_DIR / "Simes_all_GO_BP_results.csv",
        index=False
    )

print("\n========================================")
print("SIMES SENSITIVITY ANALYSIS COMPLETE")
print("========================================")
print("Output folder:", OUTPUT_DIR)
