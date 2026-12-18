
from pathlib import Path
import scanpy as sc
import pandas as pd

ROOT = Path.cwd()
DATA = ROOT / "data" / "GSE163836_prepared.h5ad"
RESULTS = ROOT / "results"
RESULTS.mkdir(exist_ok=True)

print("Loading dataset...")

adata = sc.read_h5ad(DATA)

# Keep only FCIBC02 parental and resistant populations
adata = adata[
    adata.obs["group"].isin(["FCIBC02", "FCIBC02PR"])
].copy()

# Use original counts
if "original_counts" in adata.layers:
    adata.X = adata.layers["original_counts"].copy()

# Normalize and log transform
sc.pp.normalize_total(adata, target_sum=10000)
sc.pp.log1p(adata)

print("Running differential expression...")

sc.tl.rank_genes_groups(
    adata,
    groupby="group",
    groups=["FCIBC02PR"],
    reference="FCIBC02",
    method="wilcoxon",
    corr_method="benjamini-hochberg",
    pts=True
)

# Extract results
de = sc.get.rank_genes_groups_df(
    adata,
    group="FCIBC02PR"
)

de = de.rename(columns={
    "names": "Gene",
    "scores": "Test_statistic",
    "logfoldchanges": "Log2FC",
    "pvals": "P_value",
    "pvals_adj": "FDR",
    "pct_nz_group": "Pct_resistant",
    "pct_nz_reference": "Pct_parental"
})

de.to_csv(
    RESULTS / "FCIBC02_differential_expression.csv",
    index=False
)

# Significant genes
significant = de[
    (de["FDR"] < 0.05) &
    (de["Log2FC"].abs() > 0.25)
].copy()

significant.to_csv(
    RESULTS / "FCIBC02_significant_genes.csv",
    index=False
)

# Preliminary kinase-related gene-name filter
kinase_pattern = (
    r"^(CDK|MAPK|JAK|AKT|PIK3|ABL|SRC|RAF|"
    r"MTOR|ERK|PLK|AURK|FGFR|EGFR|ERBB|KIT|"
    r"MET|PDGF|BTK|FLT|GSK|DYRK|HIPK|RIPK|"
    r"CAMK|PRK|PTK|TYK|LCK|FYN|YES|LYN|"
    r"CSK|FES|TEC|SYK|ZAP|PAK|ROCK|NEK|"
    r"CHEK|ATM|ATR|WEE|TAOK|TNK|TRK)"
)

kinase_candidates = significant[
    significant["Gene"].str.contains(
        kinase_pattern,
        case=False,
        regex=True,
        na=False
    )
].copy()

kinase_candidates.to_csv(
    RESULTS / "FCIBC02_kinase_DE_candidates.csv",
    index=False
)

print("\nTotal genes tested:", len(de))
print("Significant genes:", len(significant))
print("Kinase-name candidates:", len(kinase_candidates))

print("\nTOP 20 DIFFERENTIALLY EXPRESSED GENES:")
print(
    significant.head(20)[
        ["Gene", "Log2FC", "P_value", "FDR"]
    ].to_string(index=False)
)

print("\nKINASE CANDIDATES:")
print(
    kinase_candidates[
        ["Gene", "Log2FC", "P_value", "FDR"]
    ].to_string(index=False)
)

print("\nAnalysis completed.")

