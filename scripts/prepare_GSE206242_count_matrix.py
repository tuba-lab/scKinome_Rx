
import pandas as pd
import gzip
from pathlib import Path

# Project paths
BASE_DIR = Path(__file__).resolve().parents[2]
DATA_DIR = BASE_DIR / "data" / "GSE206242_RAW"
RESULTS_DIR = BASE_DIR / "results"

RESULTS_DIR.mkdir(exist_ok=True)

# Sample files and their labels
sample_files = {
    "SUM159_Parental_1": "GSM6248611_Reads_SUM_159_Parental_experiment__1.txt.gz",
    "SUM159_Resistant_1": "GSM6248612_Reads_SUM_159_PTX_Resistant_experiment__1.txt.gz",
    "SUM159_Parental_2": "GSM6248613_Reads_SUM_159_Parental_experiment__2.txt.gz",
    "SUM159_Resistant_2": "GSM6248614_Reads_SUM_159_PTX_Resistant_experiment__2.txt.gz"
}

count_data = {}

# Read each sample
for sample_name, filename in sample_files.items():

    file_path = DATA_DIR / filename

    df = pd.read_csv(
        file_path,
        sep="\t",
        header=None,
        compression="gzip",
        names=["Gene", sample_name]
    )

    count_data[sample_name] = df.set_index("Gene")[sample_name]

# Combine samples
count_matrix = pd.DataFrame(count_data)

# Verify matrix
print("Count matrix dimensions:", count_matrix.shape)
print("Missing values:", count_matrix.isna().sum().sum())
print("Duplicate genes:", count_matrix.index.duplicated().sum())

# Check count values
print("Negative values:", (count_matrix < 0).sum().sum())
print("Non-integer values:", ((count_matrix % 1) != 0).sum().sum())

# Save matrix
output_file = RESULTS_DIR / "GSE206242_gene_count_matrix.csv"
count_matrix.to_csv(output_file, index_label="Gene")

print("\nCombined count matrix saved:")
print(output_file)

print("\nFirst five genes:")
print(count_matrix.head())
