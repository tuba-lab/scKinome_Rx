
import scanpy as sc

file_path = "data/GSE163836_prepared.h5ad"

adata = sc.read_h5ad(file_path)

print("\n========== DATASET INFORMATION ==========")
print("Shape:", adata.shape)

print("\n========== METADATA COLUMNS ==========")
print(adata.obs.columns.tolist())

print("\n========== CELL COUNTS BY CELL LINE ==========")
print(adata.obs["cell_line"].value_counts() if "cell_line" in adata.obs else "No cell_line column")

print("\n========== ALL OBSERVATION METADATA ==========")
print(adata.obs.head(10).to_string())

print("\n========== GROUP-RELATED COLUMNS ==========")

for col in adata.obs.columns:
    if any(word in col.lower() for word in
           ["group", "sample", "patient", "condition",
            "treatment", "batch", "replicate", "cell_line"]):
        print(f"\n{col}:")
        print(adata.obs[col].value_counts(dropna=False).head(20))

print("\n========== EXPRESSION LAYERS ==========")
print(list(adata.layers.keys()))

print("\nInspection completed.")

