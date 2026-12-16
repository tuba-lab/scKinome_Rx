
from pathlib import Path
import pandas as pd
from scipy.io import mmread

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"

matrix = mmread(DATA / "GSE163836_expression_matrix.mtx")
genes = pd.read_csv(
    DATA / "GSE163836_gene_names.txt", header=None
)[0]

print("Matrix type:", type(matrix))
print("Matrix shape:", matrix.shape)
print("Nonzero expression values:", matrix.nnz)
print("Minimum stored value:", matrix.data.min())
print("Maximum stored value:", matrix.data.max())
print("Mean stored nonzero value:", matrix.data.mean())
print("Fraction of zeros:",
      1 - matrix.nnz / (matrix.shape[0] * matrix.shape[1]))

print("\nExample gene names:")
print(genes.head(20).to_list())

kinase_genes = genes[
    genes.str.contains(r"^(AKT|MAPK|CDK|SRC|JAK|ABL|PIK3|MTOR|ERK)", case=False, regex=True)
]
print("\nExample kinase-related gene names:")
print(kinase_genes.head(40).to_list())
print("Matching names:", len(kinase_genes))
