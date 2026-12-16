
# ============================================================
# GSE86839: GO Biological Process Enrichment
# Acquired-resistant vs Residual cells
#
# Positive logFC = higher in Acquired-resistant
# Negative logFC = higher in Residual
# ============================================================

import os
import pandas as pd
import gseapy as gp
import matplotlib.pyplot as plt

# 1. Project paths
PROJECT_DIR = os.getcwd()

INPUT_FILE = os.path.join(
    PROJECT_DIR,
    "results",
    "GSE86839_acquired_vs_residual",
    "Acquired_vs_Residual_all_genes.csv"
)

OUTPUT_DIR = os.path.join(
    PROJECT_DIR,
    "results",
    "GSE86839_acquired_vs_residual",
    "GO_enrichment"
)

os.makedirs(OUTPUT_DIR, exist_ok=True)

# 2. Read differential expression results
if not os.path.exists(INPUT_FILE):
    raise FileNotFoundError(f"Input file not found: {INPUT_FILE}")

df = pd.read_csv(INPUT_FILE)

required_columns = ["Gene_Symbol", "logFC", "adj.P.Val"]

for col in required_columns:
    if col not in df.columns:
        raise ValueError(f"Missing required column: {col}")

df = df.dropna(subset=required_columns).copy()

df["Gene_Symbol"] = df["Gene_Symbol"].astype(str).str.strip()
df = df[df["Gene_Symbol"] != ""]

# 3. Define background: all genes tested in this comparison
background = sorted(df["Gene_Symbol"].unique().tolist())

# 4. Select significant genes by direction
significant = df[df["adj.P.Val"] < 0.05].copy()

acquired_up = sorted(
    significant.loc[
        significant["logFC"] > 0, "Gene_Symbol"
    ].unique().tolist()
)

residual_up = sorted(
    significant.loc[
        significant["logFC"] < 0, "Gene_Symbol"
    ].unique().tolist()
)

gene_lists = {
    "acquired_higher": acquired_up,
    "residual_higher": residual_up
}

print("\n========== INPUT SUMMARY ==========")
print("Background genes:", len(background))
print("Significant genes:", len(significant))
print("Higher in acquired:", len(acquired_up))
print("Higher in residual:", len(residual_up))

# Save input gene lists
pd.DataFrame({"Gene_Symbol": background}).to_csv(
    os.path.join(OUTPUT_DIR, "background_genes.csv"),
    index=False
)

for name, genes in gene_lists.items():
    pd.DataFrame({"Gene_Symbol": genes}).to_csv(
        os.path.join(OUTPUT_DIR, f"{name}_genes.csv"),
        index=False
    )

# 5. Run GO Biological Process enrichment
library = "GO_Biological_Process_2025"

for name, genes in gene_lists.items():

    print(f"\nRunning enrichment for: {name}")
    print("Input genes:", len(genes))

    if len(genes) == 0:
        print("No genes in this direction. Skipping.")
        continue

    enrichment = gp.enrichr(
        gene_list=genes,
        gene_sets=library,
        organism="human",
        background=background,
        outdir=None,
        cutoff=1.0
    )

    results = enrichment.results.copy()

    if results.empty:
        print("No enrichment results returned.")
        continue

    results = results.sort_values(
        "Adjusted P-value"
    )

    # Save all enrichment results
    output_csv = os.path.join(
        OUTPUT_DIR,
        f"{name}_GO_results.csv"
    )

    results.to_csv(output_csv, index=False)

    # Save significant pathways
    significant_pathways = results[
        results["Adjusted P-value"] < 0.05
    ].copy()

    significant_pathways.to_csv(
        os.path.join(
            OUTPUT_DIR,
            f"{name}_GO_significant.csv"
        ),
        index=False
    )

    print("Pathways tested:", len(results))
    print(
        "Significant pathways:",
        len(significant_pathways)
    )

    print("\nTop 10 pathways:")
    print(
        significant_pathways[
            ["Term", "Adjusted P-value", "Combined Score"]
        ].head(10).to_string(index=False)
    )

    # 6. Create dot plot of top significant pathways
    if not significant_pathways.empty:

        top = significant_pathways.head(20).copy()

        top = top.sort_values(
            "Adjusted P-value",
            ascending=False
        )

        top["minus_log10_FDR"] = -(
            top["Adjusted P-value"].clip(lower=1e-300)
            .apply(lambda x: __import__("math").log10(x))
        )

        plt.figure(figsize=(11, 8))

        scatter = plt.scatter(
            top["Combined Score"],
            range(len(top)),
            s=top["minus_log10_FDR"] * 35,
            c=top["minus_log10_FDR"],
            alpha=0.8
        )

        plt.yticks(
            range(len(top)),
            top["Term"],
            fontsize=8
        )

        plt.xlabel("Combined Enrichment Score")
        plt.ylabel("GO Biological Process")
        plt.title(f"GO Enrichment: {name}")

        plt.colorbar(
            scatter,
            label="-log10 Adjusted P-value"
        )

        plt.tight_layout()

        plt.savefig(
            os.path.join(
                OUTPUT_DIR,
                f"{name}_GO_dotplot.png"
            ),
            dpi=300,
            bbox_inches="tight"
        )

        plt.close()

print("\n====================================")
print("GO ENRICHMENT ANALYSIS COMPLETED")
print("Results saved in:")
print(OUTPUT_DIR)
print("====================================")
