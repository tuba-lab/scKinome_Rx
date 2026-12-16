
import pandas as pd
import gseapy as gp
from pathlib import Path
import traceback

# ============================================================
# 1. PROJECT PATHS
# ============================================================

BASE = Path(__file__).resolve().parent.parent
RESULTS = BASE / "results"

OUTPUT = RESULTS / "mitochondrial_pathway_analysis"
OUTPUT.mkdir(parents=True, exist_ok=True)

# ============================================================
# 2. INPUT DATASETS
# ============================================================

datasets = {
    "GSE206242": {
        "file": RESULTS / "GSE206242_DESeq2" /
                "GSE206242_DESeq2_all_genes.csv",
        "gene": "Gene",
        "effect": "log2FoldChange",
        "fdr": "padj"
    },

    "GSE86839_Acquired_vs_Naive": {
        "file": RESULTS / "GSE86839_gene_level_limma" /
                "acquired_vs_naive_gene_level.csv",
        "gene": "Gene_Symbol",
        "effect": "logFC",
        "fdr": "adj.P.Val"
    },

    "GSE86839_Residual_vs_Naive": {
        "file": RESULTS / "GSE86839_gene_level_limma" /
                "residual_vs_naive_gene_level.csv",
        "gene": "Gene_Symbol",
        "effect": "logFC",
        "fdr": "adj.P.Val"
    }
}

# ============================================================
# 3. PATHWAY DATABASES
# ============================================================

pathway_databases = [
    "GO_Biological_Process_2023",
    "Reactome_2022",
    "KEGG_2021_Human"
]

# ============================================================
# 4. ANALYSIS FUNCTION
# ============================================================

def run_pathway_analysis(dataset_name, config):

    print("\n" + "=" * 70)
    print("ANALYSING:", dataset_name)
    print("=" * 70)

    file_path = config["file"]

    if not file_path.exists():
        print("ERROR: Input file not found:")
        print(file_path)
        return False

    # --------------------------------------------------------
    # Load dataset
    # --------------------------------------------------------

    try:
        df = pd.read_csv(file_path)

    except Exception as error:
        print("Could not read input file:", error)
        return False

    required_columns = [
        config["gene"],
        config["effect"],
        config["fdr"]
    ]

    missing_columns = [
        col for col in required_columns
        if col not in df.columns
    ]

    if missing_columns:
        print("Missing columns:", missing_columns)
        print("Available columns:", df.columns.tolist())
        return False

    # --------------------------------------------------------
    # Clean data
    # --------------------------------------------------------

    df = df[required_columns].copy()

    df.columns = ["Gene", "Effect", "FDR"]

    df["Gene"] = (
        df["Gene"]
        .astype(str)
        .str.strip()
        .str.upper()
    )

    df["Effect"] = pd.to_numeric(
        df["Effect"], errors="coerce"
    )

    df["FDR"] = pd.to_numeric(
        df["FDR"], errors="coerce"
    )

    df = df.dropna(
        subset=["Gene", "Effect", "FDR"]
    )

    df = df[
        (df["Gene"] != "") &
        (~df["Gene"].isin(["NAN", "NONE"]))
    ]

    # Remove duplicate gene symbols
    df = df.drop_duplicates(
        subset="Gene",
        keep="first"
    )

    # --------------------------------------------------------
    # Identify significant genes
    # --------------------------------------------------------

    significant = df[
        df["FDR"] < 0.05
    ].copy()

    up_genes = significant[
        significant["Effect"] > 0
    ]["Gene"].tolist()

    down_genes = significant[
        significant["Effect"] < 0
    ]["Gene"].tolist()

    print("\nDATASET SUMMARY")
    print("-" * 45)
    print("Total genes tested:", len(df))
    print("Significant genes:", len(significant))
    print("Increased genes:", len(up_genes))
    print("Decreased genes:", len(down_genes))

    # --------------------------------------------------------
    # Create output folder
    # --------------------------------------------------------

    dataset_folder = OUTPUT / dataset_name
    dataset_folder.mkdir(
        parents=True,
        exist_ok=True
    )

    significant.to_csv(
        dataset_folder / "significant_genes.csv",
        index=False
    )

    # Save separate gene lists
    pd.DataFrame({"Gene": up_genes}).to_csv(
        dataset_folder / "increased_genes.csv",
        index=False
    )

    pd.DataFrame({"Gene": down_genes}).to_csv(
        dataset_folder / "decreased_genes.csv",
        index=False
    )

    # --------------------------------------------------------
    # Run enrichment separately for up/down genes
    # --------------------------------------------------------

    groups = {
        "Increased": up_genes,
        "Decreased": down_genes
    }

    successful_analyses = 0

    for group_name, gene_list in groups.items():

        print("\n" + "-" * 55)
        print("PATHWAY ANALYSIS:", group_name)
        print("-" * 55)

        if len(gene_list) < 5:
            print(
                "Skipped: fewer than 5 significant genes."
            )
            continue

        try:

            enrichment = gp.enrichr(
                gene_list=gene_list,
                gene_sets=pathway_databases,
                organism="human",
                outdir=None,
                cutoff=1.0
            )

            result = enrichment.results

            if result is None or result.empty:
                print("No enrichment results returned.")
                continue

            # ------------------------------------------------
            # Clean enrichment results
            # ------------------------------------------------

            result["Adjusted P-value"] = pd.to_numeric(
                result["Adjusted P-value"],
                errors="coerce"
            )

            result["P-value"] = pd.to_numeric(
                result["P-value"],
                errors="coerce"
            )

            result = result.sort_values(
                "Adjusted P-value"
            )

            # ------------------------------------------------
            # Save all enrichment results
            # ------------------------------------------------

            output_file = (
                dataset_folder /
                f"{group_name.lower()}_pathway_enrichment.csv"
            )

            result.to_csv(
                output_file,
                index=False
            )

            successful_analyses += 1

            # ------------------------------------------------
            # Display top pathways
            # ------------------------------------------------

            print("\nTOP 15 ENRICHED PATHWAYS")

            columns_to_display = [
                col for col in [
                    "Gene_set",
                    "Term",
                    "Adjusted P-value",
                    "Combined Score"
                ]
                if col in result.columns
            ]

            print(
                result[columns_to_display]
                .head(15)
                .to_string(index=False)
            )

            # ------------------------------------------------
            # Significant pathways
            # ------------------------------------------------

            significant_pathways = result[
                result["Adjusted P-value"] < 0.05
            ]

            print(
                "\nNumber of significant pathways:",
                len(significant_pathways)
            )

            if len(significant_pathways) > 0:

                significant_pathways.to_csv(
                    dataset_folder /
                    f"{group_name.lower()}_significant_pathways.csv",
                    index=False
                )

                print("\nSignificant pathways saved.")

            else:
                print(
                    "No pathways passed adjusted P-value < 0.05."
                )

            print("\nFull results saved:", output_file)

        except Exception as error:

            print("\nENRICHMENT ERROR:")
            print(error)

            traceback.print_exc()

    # --------------------------------------------------------
    # Dataset-level status
    # --------------------------------------------------------

    if successful_analyses > 0:
        print(
            "\nDataset analysis completed.",
            successful_analyses,
            "enrichment analyses succeeded."
        )
        return True

    print(
        "\nWARNING: No enrichment analysis succeeded "
        "for this dataset."
    )

    return False


# ============================================================
# 5. RUN ALL DATASETS
# ============================================================

print("\n" + "=" * 70)
print("MITOCHONDRIAL PATHWAY ENRICHMENT ANALYSIS")
print("=" * 70)

status = {}

for dataset_name, config in datasets.items():

    status[dataset_name] = run_pathway_analysis(
        dataset_name,
        config
    )

# ============================================================
# 6. FINAL SUMMARY
# ============================================================

print("\n" + "=" * 70)
print("FINAL ANALYSIS SUMMARY")
print("=" * 70)

for dataset_name, success in status.items():

    if success:
        print(dataset_name, ": SUCCESS")
    else:
        print(dataset_name, ": FAILED OR NO RESULTS")

successful_datasets = sum(status.values())

print("\nDatasets successfully analysed:",
      successful_datasets, "/", len(datasets))

print("\nResults folder:")
print(OUTPUT)

print("\nScript execution finished.")
