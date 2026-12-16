import pandas as pd

df = pd.read_csv("results/paclitaxel_cell_metadata.csv")

print("=" * 50)
print("CELL LINE-SPECIFIC RESPONSE AUDIT")
print("=" * 50)

# Count response groups in each cell line
table = pd.crosstab(
    df["cell_type"],
    df["response"],
    margins=True
)

print("\nResponse distribution:")
print(table)

# Calculate percentages
percentage = pd.crosstab(
    df["cell_type"],
    df["response"],
    normalize="index"
) * 100

print("\nResponse percentages:")
print(percentage.round(2))

# Check batch and cell-line relationship
print("\nBatch versus cell line:")
print(pd.crosstab(df["batch"], df["cell_type"]))

# Save results
table.to_csv("results/cell_line_response_audit.csv")
percentage.to_csv("results/cell_line_response_percentages.csv")

print("\nAudit completed successfully.")