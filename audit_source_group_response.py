print("AUDIT SCRIPT STARTED")

import pandas as pd

df = pd.read_csv("results/step5_integrated_source_mapping.csv")

print("\n===== SOURCE, ORIGINAL GROUP AND RESPONSE AUDIT =====")

summary = (
    df.groupby(
        ["source", "cell_type", "original_group", "response"],
        dropna=False
    )
    .size()
    .reset_index(name="cell_count")
)

print(summary.to_string(index=False))

print("\n===== DUPLICATE CELL IDs =====")
print(df["cell_id"].duplicated().sum())

print("\n===== MISSING VALUES =====")
print(df.isnull().sum())