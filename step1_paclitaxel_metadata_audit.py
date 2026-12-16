
import scanpy as sc
import pandas as pd
from pathlib import Path

# ==========================================
# STEP 1: PROJECT PATHS
# ==========================================

PROJECT = Path(r"C:\Users\SAMSUNG\Desktop\scKinome_Rx")

DATA = PROJECT / "data"
RESULTS = PROJECT / "results"

RESULTS.mkdir(parents=True, exist_ok=True)

FILE = DATA / "paclitaxel.h5ad"

print("\n" + "=" * 60)
print("       scKinome-Rx: PACLITAXEL METADATA AUDIT")
print("=" * 60)

# ==========================================
# STEP 2: CHECK FILE
# ==========================================

if not FILE.exists():
    raise FileNotFoundError(
        f"Paclitaxel dataset not found: {FILE}"
    )

print("\nLoading Paclitaxel dataset...")
print("File:", FILE)

# ==========================================
# STEP 3: LOAD DATASET
# ==========================================

adata = sc.read_h5ad(FILE)

print("\n========== DATASET OVERVIEW ==========")

print("Number of cells:", adata.n_obs)
print("Number of genes:", adata.n_vars)

print("Dataset shape:", adata.shape)

# ==========================================
# STEP 4: INSPECT METADATA
# ==========================================

metadata = adata.obs.copy()

metadata.index.name = "cell_id"

print("\n========== METADATA COLUMNS ==========")

for col in metadata.columns:
    print(col)

# Export complete cell metadata
metadata.to_csv(
    RESULTS / "paclitaxel_cell_metadata.csv"
)

# ==========================================
# STEP 5: COLUMN-WISE AUDIT
# ==========================================

report_path = RESULTS / "paclitaxel_metadata_report.txt"

with open(report_path, "w", encoding="utf-8") as f:

    f.write("SC KINOME-RX PACLITAXEL METADATA AUDIT\n")
    f.write("=" * 60 + "\n\n")

    f.write(f"Number of cells: {adata.n_obs}\n")
    f.write(f"Number of genes: {adata.n_vars}\n")

    for col in metadata.columns:

        f.write("\n" + "-" * 50 + "\n")
        f.write(f"COLUMN: {col}\n")
        f.write("-" * 50 + "\n")

        f.write(
            f"Unique values: {metadata[col].nunique(dropna=True)}\n"
        )

        f.write(
            f"Missing values: {metadata[col].isna().sum()}\n\n"
        )

        f.write(
            str(metadata[col].value_counts(dropna=False))
        )

        f.write("\n")

        print(f"\nColumn: {col}")
        print("Unique values:", metadata[col].nunique())

        if metadata[col].nunique(dropna=True) <= 30:
            print(metadata[col].value_counts(dropna=False))

# ==========================================
# STEP 6: IDENTIFY IMPORTANT COLUMNS
# ==========================================

keywords = [
    "response",
    "resist",
    "sensitive",
    "group",
    "condition",
    "treatment",
    "sample",
    "patient",
    "cell",
    "line",
    "batch",
    "orig.ident"
]

important_columns = []

for col in metadata.columns:

    if any(word in col.lower() for word in keywords):
        important_columns.append(col)

print("\n========== IMPORTANT METADATA COLUMNS ==========")

for col in important_columns:
    print("\n", col)
    print(metadata[col].value_counts(dropna=False).head(30))

# ==========================================
# STEP 7: PAIRWISE METADATA COMPARISONS
# ==========================================

print("\n========== POSSIBLE GROUP COMPARISONS ==========")

with open(report_path, "a", encoding="utf-8") as f:

    f.write("\n\nIMPORTANT METADATA COLUMNS\n")
    f.write("=" * 60 + "\n")

    for col in important_columns:

        f.write(f"\n{col}\n")
        f.write(str(metadata[col].value_counts(dropna=False)))
        f.write("\n")

# ==========================================
# STEP 8: EXPORT DATASET INFORMATION
# ==========================================

summary = pd.DataFrame({
    "metadata_column": metadata.columns,
    "data_type": [
        str(metadata[col].dtype)
        for col in metadata.columns
    ],
    "unique_values": [
        metadata[col].nunique(dropna=True)
        for col in metadata.columns
    ],
    "missing_values": [
        metadata[col].isna().sum()
        for col in metadata.columns
    ]
})

summary.to_csv(
    RESULTS / "paclitaxel_metadata_summary.csv",
    index=False
)

# ==========================================
# STEP 9: CHECK CELL LINE AND BATCH
# ==========================================

print("\n========== CELL LINE / BATCH AUDIT ==========")

cell_line_cols = [
    c for c in metadata.columns
    if "line" in c.lower()
]

batch_cols = [
    c for c in metadata.columns
    if "batch" in c.lower()
]

for cell_col in cell_line_cols:
    for batch_col in batch_cols:

        print(f"\nComparing {cell_col} vs {batch_col}")

        cross_tab = pd.crosstab(
            metadata[cell_col],
            metadata[batch_col],
            dropna=False
        )

        print(cross_tab)

        cross_tab.to_csv(
            RESULTS /
            f"cross_tab_{cell_col}_{batch_col}.csv"
        )

# ==========================================
# STEP 10: FINISH
# ==========================================

print("\n" + "=" * 60)
print("METADATA AUDIT COMPLETED")
print("=" * 60)

print("\nGenerated files:")

for file in RESULTS.iterdir():
    print(file.name)

print("\nCheck your results folder:")
print(RESULTS)

