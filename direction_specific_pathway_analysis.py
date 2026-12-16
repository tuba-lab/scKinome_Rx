
from pathlib import Path
import pandas as pd
import gseapy as gp

# --------------------------------------------------
# 1. Paths
# --------------------------------------------------

BASE = Path(__file__).resolve().parent

input_file = (
    BASE / "results" / "integrated" /
    "scKinome_integrated_results.csv"
)

output_dir = (
    BASE / "results" / "direction_specific_enrichment"
)
output_dir.mkdir(parents=True, exist_ok=True)

# --------------------------------------------------
# 2. Read integrated results
# --------------------------------------------------

print("Reading integrated results...")

df = pd.read_csv(input_file)

required_columns = [
    "gene",
    "single_cell_expression_difference",
    "single_cell_direction",
    "bulk_direction",
    "pSTAT3_direction"
]

missing = [col for col in required_columns if col not in df.columns]

if missing:
    raise ValueError(f"Missing columns: {missing}")

# --------------------------------------------------
# 3. Define gene groups
# --------------------------------------------------

upregulated = (
    df.loc[
        df["single_cell_expression_difference"] > 0,
        "gene"
    ]
    .dropna()
    .str.upper()
    .unique()
    .tolist()
)

downregulated = (
    df.loc[
        df["single_cell_expression_difference"] < 0,
        "gene"
    ]
    .dropna()
    .str.upper()
    .unique()
    .tolist()
)

consistent = df[
    (df["single_cell_direction"] == df["bulk_direction"]) &
    (df["bulk_direction"] == df["pSTAT3_direction"]) &
    (df["single_cell_direction"].isin(["Increased", "Decreased"]))
].copy()

consistent_up = consistent.loc[
    consistent["single_cell_direction"] == "Increased", "gene"
].dropna().str.upper().tolist()

consistent_down = consistent.loc[
    consistent["single_cell_direction"] == "Decreased", "gene"
].dropna().str.upper().tolist()

gene_groups = {
    "Upregulated_single_cell": upregulated,
    "Downregulated_single_cell": downregulated,
    "Consistent_upregulated_all_three": consistent_up,
    "Consistent_downregulated_all_three": consistent_down
}

# --------------------------------------------------
# 4. Save gene lists
# --------------------------------------------------

print("\nGene group summary:")

for group_name, genes in gene_groups.items():
    print(f"\n{group_name}: {len(genes)} genes")
    print(genes)

    pd.DataFrame({"gene": genes}).to_csv(
        output_dir / f"{group_name}_genes.csv",
        index=False
    )

# --------------------------------------------------
# 5. Pathway databases
# --------------------------------------------------

databases = [
    "GO_Biological_Process_2023",
    "KEGG_2021_Human",
    "Reactome_2022"
]

# --------------------------------------------------
# 6. Run direction-specific enrichment
# --------------------------------------------------

# The consistent groups are very small (2 and 3 genes).
# We export them but do not treat their enrichment as reliable.
groups_to_analyse = {
    "Upregulated_single_cell": upregulated,
    "Downregulated_single_cell": downregulated
}

for group_name, genes in groups_to_analyse.items():

    print("\n" + "=" * 60)
    print("ANALYSING:", group_name)
    print("Number of genes:", len(genes))
    print("=" * 60)

    if len(genes) < 5:
        print("Too few genes for meaningful enrichment.")
        continue

    for database in databases:

        print("\nRunning:", database)

        try:
            result = gp.enrichr(
                gene_list=genes,
                gene_sets=database,
                organism="human",
                outdir=None,
                cutoff=1.0
            )

            if result.results is None or result.results.empty:
                print("No results returned.")
                continue

            result_df = result.results.copy()

            # Sort by adjusted P-value
            result_df = result_df.sort_values(
                "Adjusted P-value"
            )

            output_file = (
                output_dir /
                f"{group_name}_{database}_results.csv"
            )

            result_df.to_csv(output_file, index=False)

            print("Saved:", output_file)

            columns_to_show = [
                "Term",
                "Overlap",
                "P-value",
                "Adjusted P-value",
                "Genes"
            ]

            print("\nTop 10 terms:")
            print(
                result_df[columns_to_show]
                .head(10)
                .to_string(index=False)
            )

        except Exception as error:
            print(
                f"Could not analyse {database}: {error}"
            )

print("\n" + "=" * 60)
print("DIRECTION-SPECIFIC ANALYSIS COMPLETED")
print("Output folder:", output_dir)
print("=" * 60)
