
import scanpy as sc
import pandas as pd
from pathlib import Path

PROJECT = Path(r"C:\Users\SAMSUNG\Desktop\scKinome_Rx")
DATA = PROJECT / "data"
RESULTS = PROJECT / "results"

# ==========================================
# 1. LOAD INTEGRATED DATASET
# ==========================================

adata = sc.read_h5ad(DATA / "paclitaxel.h5ad")

integrated = adata.obs.copy()

integrated["cell_id"] = integrated.index.astype(str)

print("\nINTEGRATED DATASET")
print(integrated.shape)

# ==========================================
# 2. LOAD GSE163836 METADATA
# ==========================================

gse163836 = pd.read_csv(
    DATA / "GSE163836_cell_metadata.csv"
)

# Extract original barcode from prefixed cell ID
gse163836["barcode"] = (
    gse163836["cell_id"]
    .str.split("_", n=1)
    .str[-1]
)

print("\nGSE163836 GROUP COUNTS")
print(gse163836["group"].value_counts())

# ==========================================
# 3. LOAD GSE131984 METADATA
# ==========================================

gse131984 = pd.read_csv(
    DATA / "GSE131984_scRNA_metadata.txt",
    sep="\t",
    index_col=0
)

gse131984.index.name = "barcode"

gse131984 = gse131984.reset_index()

print("\nGSE131984 CONDITION COUNTS")
print(gse131984["orig.ident"].value_counts())

# ==========================================
# 4. MATCH CELL BARCODES
# ==========================================

integrated["barcode"] = (
    integrated["cell_id"]
    .str.split("_", n=1)
    .str[-1]
)

integrated["source"] = "unmatched"
integrated["original_group"] = "unknown"

# Match against GSE163836
gse163_lookup = gse163836.drop_duplicates(
    "barcode"
).set_index("barcode")["group"]

mask163 = integrated["barcode"].isin(
    gse163_lookup.index
)

integrated.loc[mask163, "source"] = "GSE163836"

integrated.loc[mask163, "original_group"] = (
    integrated.loc[mask163, "barcode"]
    .map(gse163_lookup)
)

# Match remaining cells against GSE131984
remaining = integrated["source"] == "unmatched"

gse131_lookup = gse131984.drop_duplicates(
    "barcode"
).set_index("barcode")["orig.ident"]

mask131 = (
    remaining &
    integrated["barcode"].isin(gse131_lookup.index)
)

integrated.loc[mask131, "source"] = "GSE131984"

integrated.loc[mask131, "original_group"] = (
    integrated.loc[mask131, "barcode"]
    .map(gse131_lookup)
)

# ==========================================
# 5. REPORT MATCHING RESULTS
# ==========================================

print("\n========== SOURCE MATCHING ==========")

print(integrated["source"].value_counts())

print("\n========== ORIGINAL GROUP MAPPING ==========")

print(
    pd.crosstab(
        integrated["source"],
        integrated["original_group"]
    )
)

print("\n========== RESPONSE VS ORIGINAL GROUP ==========")

print(
    pd.crosstab(
        integrated["original_group"],
        integrated["response"]
    )
)

print("\n========== CELL LINE VS SOURCE ==========")

print(
    pd.crosstab(
        integrated["cell_type"],
        integrated["source"]
    )
)

# ==========================================
# 6. EXPORT RESULTS
# ==========================================

integrated.to_csv(
    RESULTS / "step5_integrated_source_mapping.csv",
    index=False
)

pd.crosstab(
    integrated["source"],
    integrated["original_group"]
).to_csv(
    RESULTS / "step5_source_group_counts.csv"
)

pd.crosstab(
    integrated["original_group"],
    integrated["response"]
).to_csv(
    RESULTS / "step5_original_group_vs_response.csv"
)

print("\nAUDIT COMPLETE")
print("Results saved in:", RESULTS)
