
import pandas as pd
from pathlib import Path

# Project results folder
results = Path("results")

pac_file = results / "paclitaxel_metadata.csv"
pal_file = results / "palbociclib_metadata.csv"

# Load metadata
pac = pd.read_csv(pac_file, index_col=0)
pal = pd.read_csv(pal_file, index_col=0)

print("\n========== PACLITAXEL ==========")
print("Response counts:")
print(pac["response"].value_counts(dropna=False).sort_index())

print("\nResponse by cell line:")
print(pd.crosstab(pac["cell_type"], pac["response"]))

print("\nResponse by batch:")
print(pd.crosstab(pac["batch"], pac["response"]))

print("\n========== PALBOCICLIB ==========")
print("Drug counts:")
print(pal["drug"].value_counts(dropna=False))

print("\nResponse counts:")
print(pal["response"].value_counts(dropna=False).sort_index())

print("\nDrug versus response:")
print(pd.crosstab(pal["drug"], pal["response"], dropna=False))

# Compare cells shared by both datasets
shared = pac.index.intersection(pal.index)

print("\n========== SHARED CELLS ==========")
print("Number of shared cells:", len(shared))

if len(shared) > 0:
    comparison = pd.DataFrame({
        "pac_response": pac.loc[shared, "response"],
        "pac_cell_type": pac.loc[shared, "cell_type"],
        "pac_batch": pac.loc[shared, "batch"],
        "pal_drug": pal.loc[shared, "drug"],
        "pal_response": pal.loc[shared, "response"],
        "pal_batch": pal.loc[shared, "batch"],
    })

    print("\nShared-cell metadata:")
    print(comparison.head(10).to_string())

    print("\nPaclitaxel response versus Palbociclib drug:")
    print(pd.crosstab(
        comparison["pac_response"],
        comparison["pal_drug"],
        dropna=False
    ))

    comparison.to_csv(results / "shared_response_audit.csv")
    print("\nSaved: results/shared_response_audit.csv")

print("\nAudit complete. No original data was changed.")
