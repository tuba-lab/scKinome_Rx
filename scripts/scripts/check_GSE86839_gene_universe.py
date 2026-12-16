
from pathlib import Path
import pandas as pd

BASE_DIR = Path(__file__).resolve().parents[2]

DATA_DIR = (
    BASE_DIR
    / "results"
    / "GSE86839_limma"
    / "pathway_enrichment"
)

files = [
    "background_genes.csv",
    "acquired_up_genes.csv",
    "acquired_down_genes.csv",
    "residual_up_genes.csv",
    "residual_down_genes.csv",
]

print("\n========== GSE86839 GENE UNIVERSE CHECK ==========\n")

gene_sets = {}

for filename in files:

    filepath = DATA_DIR / filename

    print(f"\nFILE: {filename}")
    print("-" * 55)

    if not filepath.exists():
        print("FILE NOT FOUND!")
        continue

    df = pd.read_csv(filepath)

    print("Rows:", len(df))
    print("Columns:", list(df.columns))

    if df.empty:
        print("File is empty.")
        continue

    # Display a few rows to identify the gene column
    print("\nFirst five rows:")
    print(df.head().to_string(index=False))

    # Identify likely gene-symbol column
    possible_columns = [
        col for col in df.columns
        if col.lower().replace("_", "").replace(" ", "")
        in ["gene", "genes", "genesymbol", "genesymbols", "symbol"]
    ]

    if not possible_columns:
        print("\nCould not automatically identify gene column.")
        continue

    gene_col = possible_columns[0]

    genes = (
        df[gene_col]
        .dropna()
        .astype(str)
        .str.strip()
    )

    genes = genes[genes != ""]

    unique_genes = set(genes)

    gene_sets[filename] = unique_genes

    print("\nGene column:", gene_col)
    print("Total gene entries:", len(genes))
    print("Unique genes:", len(unique_genes))
    print("Duplicate entries:", len(genes) - len(unique_genes))

    # Basic formatting checks
    invalid = [
        gene for gene in unique_genes
        if gene.lower() in ["nan", "na", "none"]
        or "///" in gene
        or ";" in gene
        or "," in gene
    ]

    print("Potentially problematic entries:", len(invalid))

    if invalid:
        print("Examples:", invalid[:10])

print("\n========== GENE SET COMPARISON ==========\n")

if "background_genes.csv" in gene_sets:

    background = gene_sets["background_genes.csv"]

    print("Background unique genes:", len(background))

    for filename, genes in gene_sets.items():

        if filename == "background_genes.csv":
            continue

        overlap = genes.intersection(background)

        print(f"\n{filename}")
        print("Input genes:", len(genes))
        print("Genes present in background:", len(overlap))
        print("Genes absent from background:", len(genes - background))

print("\n========== CHECK COMPLETE ==========\n")
