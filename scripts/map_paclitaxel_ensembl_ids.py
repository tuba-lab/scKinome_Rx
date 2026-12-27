
import anndata as ad
import requests
import pandas as pd
import time
from pathlib import Path

# Paths
INPUT = Path("data/paclitaxel.h5ad")
OUTPUT = Path("results/paclitaxel_gene_annotation.csv")

# Read Ensembl gene IDs
adata = ad.read_h5ad(INPUT, backed="r")
gene_ids = adata.var_names.astype(str).tolist()
adata.file.close()

print(f"Total Ensembl IDs: {len(gene_ids)}")

session = requests.Session()
session.headers.update({
    "Content-Type": "application/json",
    "Accept": "application/json"
})

annotations = []
batch_size = 400

# Query Ensembl in batches
for start in range(0, len(gene_ids), batch_size):
    batch = gene_ids[start:start + batch_size]

    try:
        response = session.post(
            "https://rest.ensembl.org/lookup/id",
            json={"ids": batch},
            timeout=60
        )
        response.raise_for_status()
        results = response.json()

        for gene_id in batch:
            info = results.get(gene_id)

            if info:
                annotations.append({
                    "ensembl_id": gene_id,
                    "gene_symbol": info.get("display_name"),
                    "description": info.get("description"),
                    "biotype": info.get("biotype")
                })
            else:
                annotations.append({
                    "ensembl_id": gene_id,
                    "gene_symbol": None,
                    "description": None,
                    "biotype": None
                })

        print(
            f"Processed {min(start + batch_size, len(gene_ids))}"
            f"/{len(gene_ids)}"
        )

        time.sleep(0.3)

    except requests.RequestException as error:
        print(f"Error in batch starting at {start}: {error}")
        raise

# Save annotation
df = pd.DataFrame(annotations)

OUTPUT.parent.mkdir(parents=True, exist_ok=True)
df.to_csv(OUTPUT, index=False)

print("\nAnnotation completed.")
print("Total genes:", len(df))
print("Mapped genes:", df["gene_symbol"].notna().sum())
print("Unmapped genes:", df["gene_symbol"].isna().sum())
print("Saved to:", OUTPUT)
