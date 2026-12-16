import pandas as pd

# Load original metadata
original = pd.read_csv(
    "data/GSE131984_scRNA_metadata.txt",
    sep="\t",
    index_col=0
)

# Load integrated metadata
integrated = pd.read_csv(
    "results/step5_integrated_source_mapping.csv"
)

# Keep only GSE131984 cells
integrated = integrated[
    integrated["source"] == "GSE131984"
].copy()

# Compare cell IDs
original_ids = set(original.index.astype(str))
integrated_ids = set(integrated["cell_id"].astype(str))

print("===== CELL ID COMPARISON =====")

print("Original metadata cells:", len(original_ids))
print("Integrated cells:", len(integrated_ids))

print("Common cells:", len(original_ids & integrated_ids))
print("Original cells not integrated:", len(original_ids - integrated_ids))
print("Integrated cells not in original:", len(integrated_ids - original_ids))

# Original group counts
print("\n===== ORIGINAL GROUP COUNTS =====")
print(original["orig.ident"].value_counts().to_string())

# Integrated group counts
print("\n===== INTEGRATED GROUP COUNTS =====")
print(integrated["original_group"].value_counts().to_string())

# Original groups among excluded cells
excluded = original.loc[
    list(original_ids - integrated_ids)
]

print("\n===== GROUPS OF EXCLUDED CELLS =====")
print(excluded["orig.ident"].value_counts().to_string())