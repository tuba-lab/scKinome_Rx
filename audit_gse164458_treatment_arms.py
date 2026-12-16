
import pandas as pd

file_path = "results/GSE164458_matched_metadata.csv"
df = pd.read_csv(file_path)

print("Treatment arm by clinical response:\n")
table = pd.crosstab(
    df["planned_arm_code"],
    df["pathologic_complete_response"],
    margins=True
)
print(table)

print("\nResponse proportions within each arm:\n")
proportions = pd.crosstab(
    df["planned_arm_code"],
    df["pathologic_complete_response"],
    normalize="index"
).round(3)
print(proportions)

print("\nTreatment descriptions:\n")
print(
    df[["planned_arm_code", "description_of_planned_arm"]]
    .drop_duplicates()
    .sort_values("planned_arm_code")
    .to_string(index=False)
)

print("\nSaved metadata contains", len(df), "samples.")
