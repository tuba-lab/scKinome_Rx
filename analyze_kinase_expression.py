
import scanpy as sc
import pandas as pd
import numpy as np
from pathlib import Path

# ==========================================
# 1. FILE PATHS
# ==========================================

input_file = "data/GSE163836_normalized.h5ad"

output_file = Path(
    "results/FCIBC02_kinase_expression_comparison.csv"
)

# ==========================================
# 2. LOAD DATA
# ==========================================

print("Loading normalized dataset...")

adata = sc.read_h5ad(input_file)

print("Dataset shape:", adata.shape)

# ==========================================
# 3. SELECT THE TWO GROUPS
# ==========================================

parental = adata[adata.obs["group"] == "FCIBC02"].copy()

resistant = adata[adata.obs["group"] == "FCIBC02PR"].copy()

print("\nParental cells:", parental.n_obs)
print("Resistant cells:", resistant.n_obs)

# ==========================================
# 4. CANDIDATE KINASE-ASSOCIATED GENES
# ==========================================

candidate_genes = [
    "CDK4", "CDK6", "CDK5", "CDK9", "CDK12",
    "ABL2", "AKT2", "AKT3", "MAPK13", "MAPK15",
    "PIK3C2A", "EGFR", "ERBB2", "MTOR",
    "BRAF", "RAF1", "JAK1", "JAK2", "SRC"
]

# ==========================================
# 5. CHECK GENE AVAILABILITY
# ==========================================

available_genes = [
    gene for gene in candidate_genes
    if gene in adata.var_names
]

missing_genes = [
    gene for gene in candidate_genes
    if gene not in adata.var_names
]

print("\nAvailable genes:", len(available_genes))
print("Missing genes:", missing_genes)

# ==========================================

# ==========================================
# 6. CALCULATE EXPRESSION STATISTICS
# ==========================================

results = []

def extract_values(matrix):
    if hasattr(matrix, "to_memory"):
        matrix = matrix.to_memory()

    if hasattr(matrix, "toarray"):
        return matrix.toarray().ravel()

    return np.asarray(matrix).ravel()


for gene in available_genes:

    parental_values = extract_values(parental[:, gene].X)
    resistant_values = extract_values(resistant[:, gene].X)

    parental_mean = float(np.mean(parental_values))
    resistant_mean = float(np.mean(resistant_values))

    parental_median = float(np.median(parental_values))
    resistant_median = float(np.median(resistant_values))

    parental_pct = float(np.mean(parental_values > 0) * 100)
    resistant_pct = float(np.mean(resistant_values > 0) * 100)

    results.append({
        "Gene": gene,
        "Parental_mean": parental_mean,
        "Resistant_mean": resistant_mean,
        "Mean_difference_resistant_minus_parental":
            resistant_mean - parental_mean,
        "Parental_median": parental_median,
        "Resistant_median": resistant_median,
        "Parental_expressing_cells_pct": parental_pct,
        "Resistant_expressing_cells_pct": resistant_pct,
        "Difference_expressing_cells_pct":
            resistant_pct - parental_pct
    })


# ==========================================
# 7. SAVE RESULTS
# ==========================================

if not results:
    raise ValueError("No expression results were generated.")

df = pd.DataFrame(results)

print("\nGenerated columns:")
print(df.columns.tolist())

df = df.sort_values(
    by="Mean_difference_resistant_minus_parental",
    ascending=False
)

output_file.parent.mkdir(parents=True, exist_ok=True)
df.to_csv(output_file, index=False)


# ==========================================
# 8. DISPLAY RESULTS
# ==========================================

print("\n========== KINASE EXPRESSION COMPARISON ==========")
print(df.round(4).to_string(index=False))

print("\nResults saved to:", output_file)
print("\nGenes analysed:", len(df))
print("\nAnalysis completed successfully!")


# ==========================================
# 7. SAVE RESULTS
# ==========================================

df = pd.DataFrame(results)

df = df.sort_values(
    by="Mean_difference_resistant_minus_parental",
    ascending=False
)

output_file.parent.mkdir(parents=True, exist_ok=True)

df.to_csv(output_file, index=False)

# ==========================================
# 8. DISPLAY RESULTS
# ==========================================

print("\n========== KINASE EXPRESSION COMPARISON ==========")

print(df.round(4).to_string(index=False))

print("\nResults saved to:", output_file)

print("\nAnalysis completed successfully!")

