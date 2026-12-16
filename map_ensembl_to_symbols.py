
from pathlib import Path
import time
import requests
import pandas as pd
import scanpy as sc

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"
RESULTS = ROOT / "results"
RESULTS.mkdir(exist_ok=True)

# --------------------------------------------------
# 1. LOAD INTEGRATED DATASET
# --------------------------------------------------

print("Loading Paclitaxel dataset...")

adata = sc.read_h5ad(
    DATA / "paclitaxel.h5ad",
    backed="r"
)

ensembl_ids = (
    pd.Index(adata.var_names.astype(str))
    .str.replace(r"\.\d+$", "", regex=True)
    .unique()
    .tolist()
)

print("Total unique Ensembl IDs:", len(ensembl_ids))

# --------------------------------------------------
# 2. CONFIGURE ENSEMBL API
# --------------------------------------------------

url = "https://rest.ensembl.org/lookup/id"

headers = {
    "Content-Type": "application/json",
    "Accept": "application/json",
    "User-Agent": "scKinome-Rx gene annotation audit"
}

session = requests.Session()
session.headers.update(headers)

records = []

# --------------------------------------------------
# 3. FUNCTION TO PROCESS A BATCH
# --------------------------------------------------

def map_batch(batch):

    for attempt in range(3):

        try:
            response = session.post(
                url,
                json={"ids": batch},
                timeout=90
            )

            response.raise_for_status()

            result = response.json()

            batch_records = []

            for gene_id in batch:

                info = result.get(gene_id)

                if info:

                    batch_records.append({
                        "ensembl_id": gene_id,
                        "gene_symbol": info.get("display_name"),
                        "description": info.get("description"),
                        "biotype": info.get("biotype"),
                        "mapping_status": "Mapped"
                    })

                else:

                    batch_records.append({
                        "ensembl_id": gene_id,
                        "gene_symbol": None,
                        "description": None,
                        "biotype": None,
                        "mapping_status": "Not found"
                    })

            time.sleep(0.2)
            return batch_records

        except (requests.RequestException, ValueError) as error:

            print(
                f"Request failed (attempt {attempt + 1}/3):",
                str(error)[:200]
            )

            time.sleep(2 ** attempt)

    # If the batch still fails, split it into smaller batches.
    if len(batch) > 10:

        midpoint = len(batch) // 2

        print(
            "Splitting failed batch:",
            len(batch), "IDs"
        )

        return (
            map_batch(batch[:midpoint])
            + map_batch(batch[midpoint:])
        )

    # Keep API errors distinct from unmapped genes.
    print("Could not process this batch:", batch)

    return [
        {
            "ensembl_id": gene_id,
            "gene_symbol": None,
            "description": None,
            "biotype": None,
            "mapping_status": "API_ERROR"
        }
        for gene_id in batch
    ]


# --------------------------------------------------
# 4. PROCESS ALL ENSEMBL IDS
# --------------------------------------------------

batch_size = 100

for start in range(0, len(ensembl_ids), batch_size):

    batch = ensembl_ids[start:start + batch_size]

    batch_records = map_batch(batch)

    records.extend(batch_records)

    print(
        f"Processed {len(records)}/{len(ensembl_ids)}"
    )

    # Save progress after every main batch.
    progress = pd.DataFrame(
        records,
        columns=[
            "ensembl_id",
            "gene_symbol",
            "description",
            "biotype",
            "mapping_status"
        ]
    )

    progress.to_csv(
        RESULTS / "ensembl_mapping_progress.csv",
        index=False
    )

# --------------------------------------------------
# 5. SAVE FINAL MAPPING
# --------------------------------------------------

mapping = pd.DataFrame(
    records,
    columns=[
        "ensembl_id",
        "gene_symbol",
        "description",
        "biotype",
        "mapping_status"
    ]
)

output = RESULTS / "ensembl_gene_symbol_mapping.csv"

mapping.to_csv(output, index=False)

# --------------------------------------------------
# 6. MAPPING SUMMARY
# --------------------------------------------------

print("\n========== MAPPING SUMMARY ==========")

print("Total IDs:", len(mapping))

print("\nMapping status:")

if not mapping.empty:
    print(mapping["mapping_status"].value_counts())
else:
    print("No records returned.")

print("\nFirst 20 mappings:")

print(mapping.head(20).to_string(index=False))

print("\nSaved final mapping:", output)

adata.file.close()
session.close()

print("\n========== MAPPING COMPLETED ==========")
