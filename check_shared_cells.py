
import scanpy as sc

pac = sc.read_h5ad("data/paclitaxel.h5ad")
pal = sc.read_h5ad("data/palbociclib.h5ad")

pac_ids = set(pac.obs_names)
pal_ids = set(pal.obs_names)

shared = pac_ids.intersection(pal_ids)

print("Paclitaxel cells:", len(pac_ids))
print("Palbociclib cells:", len(pal_ids))
print("Shared cell IDs:", len(shared))
print("Only in Paclitaxel:", len(pac_ids - pal_ids))
print("Only in Palbociclib:", len(pal_ids - pac_ids))

print("\nFirst 10 shared cell IDs:")
print(list(sorted(shared))[:10])

print("\nPalbociclib cells by batch:")
print(pal.obs["batch"].value_counts())

print("\nDrug groups by batch:")
print(
    __import__("pandas").crosstab(
        pal.obs["batch"], pal.obs["drug"]
    )
)
