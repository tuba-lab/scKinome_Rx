
from pathlib import Path
import scanpy as sc
import pandas as pd

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"

files = {
    "prepared": DATA / "GSE163836_prepared.h5ad",
    "normalized": DATA / "GSE163836_normalized.h5ad",
    "integrated": DATA / "paclitaxel.h5ad",
}

datasets = {}

for name, path in files.items():
    adata = sc.read_h5ad(path)
    datasets[name] = adata

    print(f"\n{name}:")
    print("Cells:", adata.n_obs)
    print("Genes:", adata.n_vars)
    print("Unique gene IDs:", adata.var_names.nunique())

prepared_genes = set(datasets["prepared"].var_names)
normalized_genes = set(datasets["normalized"].var_names)
integrated_genes = set(datasets["integrated"].var_names)

print("\n========== GENE OVERLAP ==========")

print(
    "Prepared vs normalized:",
    len(prepared_genes & normalized_genes)
)

print(
    "Prepared vs integrated:",
    len(prepared_genes & integrated_genes)
)

print(
    "Normalized vs integrated:",
    len(normalized_genes & integrated_genes)
)

print(
    "Integrated genes absent from prepared:",
    len(integrated_genes - prepared_genes)
)

print(
    "Prepared genes absent from integrated:",
    len(prepared_genes - integrated_genes)
)

# Save the gene comparison
comparison = pd.DataFrame({
    "gene_id": list(integrated_genes),
})

comparison["present_prepared"] = (
    comparison["gene_id"].isin(prepared_genes)
)

comparison["present_normalized"] = (
    comparison["gene_id"].isin(normalized_genes)
)

output = ROOT / "results" / "gene_overlap_audit.csv"
output.parent.mkdir(exist_ok=True)

comparison.to_csv(output, index=False)

print("\nSaved:", output)
print("\n========== COMPLETED ==========")
