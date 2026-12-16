
import gzip
import pandas as pd
from pathlib import Path

folder = Path("data/GSE206242_raw")

files = {
    "Parental_1": "GSM6248611_Reads_SUM_159_Parental_experiment__1.txt.gz",
    "Resistant_1": "GSM6248612_Reads_SUM_159_PTX_Resistant_experiment__1.txt.gz",
    "Parental_2": "GSM6248613_Reads_SUM_159_Parental_experiment__2.txt.gz",
    "Resistant_2": "GSM6248614_Reads_SUM_159_PTX_Resistant_experiment__2.txt.gz"
}

count_tables = {}
summary = []

for sample, filename in files.items():
    path = folder / filename

    df = pd.read_csv(
        path,
        sep="\t",
        header=None,
        names=["gene", "count"],
        compression="gzip"
    )

    df["count"] = pd.to_numeric(df["count"], errors="coerce")

    print(f"\nSample: {sample}")
    print("Total rows:", len(df))
    print("Missing values:", df.isna().sum().sum())
    print("Duplicate genes:", df["gene"].duplicated().sum())
    print("Negative counts:", (df["count"] < 0).sum())

    count_tables[sample] = df.set_index("gene")["count"]

    summary.append({
        "sample": sample,
        "total_genes": len(df),
        "total_reads": df["count"].sum(),
        "zero_count_genes": (df["count"] == 0).sum(),
        "duplicate_genes": df["gene"].duplicated().sum()
    })

# Check gene consistency
gene_sets = [set(table.index) for table in count_tables.values()]

print("\n========== GENE CONSISTENCY ==========")
print("Same genes in all samples:", all(
    genes == gene_sets[0] for genes in gene_sets
))

# Create combined raw count matrix
matrix = pd.concat(count_tables, axis=1)

matrix.to_csv(
    "results/GSE206242_raw_count_matrix.csv"
)

# Save sample quality summary
summary_df = pd.DataFrame(summary)
Path("results").mkdir(exist_ok=True)

summary_df.to_csv(
    "results/GSE206242_sample_QC_summary.csv",
    index=False
)

print("\n========== SAMPLE SUMMARY ==========")
print(summary_df.to_string(index=False))

print("\nCombined count matrix saved.")
