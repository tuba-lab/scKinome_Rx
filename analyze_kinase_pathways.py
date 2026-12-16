
from pathlib import Path
import pandas as pd
import gseapy as gp

# --------------------------------------------------
# 1. Project paths
# --------------------------------------------------

BASE = Path(__file__).resolve().parent

input_file = (
    BASE / "results" / "integrated" /
    "scKinome_integrated_results.csv"
)

output_dir = BASE / "results" / "pathway_enrichment"
output_dir.mkdir(parents=True, exist_ok=True)

# --------------------------------------------------
# 2. Read integrated results
# --------------------------------------------------

print("Reading integrated gene list...")

df = pd.read_csv(input_file)

genes = (
    df["gene"]
    .dropna()
    .astype(str)
    .str.strip()
    .str.upper()
    .unique()
    .tolist()
)

print("Total candidate genes:", len(genes))
print("Genes:", genes)

# --------------------------------------------------
# 3. Define pathway databases
# --------------------------------------------------

pathway_databases = [
    "GO_Biological_Process_2023",
    "KEGG_2021_Human",
    "Reactome_2022"
]

# --------------------------------------------------
# 4. Run enrichment analysis
# --------------------------------------------------

for database in pathway_databases:

    print("\nRunning enrichment:", database)

    try:
        result = gp.enrichr(
            gene_list=genes,
            gene_sets=database,
            organism="human",
            outdir=str(output_dir / database),
            cutoff=1.0
        )

        if result.results is not None and not result.results.empty:

            output_file = (
                output_dir / f"{database}_results.csv"
            )

            result.results.to_csv(
                output_file,
                index=False
            )

            print("Results saved:", output_file)
            print("\nTop enriched terms:")

            print(
                result.results[
                    [
                        "Term",
                        "Overlap",
                        "P-value",
                        "Adjusted P-value",
                        "Genes"
                    ]
                ].head(10).to_string(index=False)
            )

        else:
            print("No enrichment results returned.")

    except Exception as error:
        print("Error with", database, ":", error)

print("\nPATHWAY ENRICHMENT ANALYSIS FINISHED.")
print("Output folder:", output_dir)
