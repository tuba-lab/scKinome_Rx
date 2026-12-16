
import gzip
import csv
import pandas as pd

expression_file = "data/GSE86839_series_matrix.txt.gz"

probes = {
    "CDK4": "16766683",
    "CDK6": "17059756",
    "DUSP1": "17002846",
    "DUSP4": "17075973",
    "FOS": "16786587",
    "JUN": "16687875"
}

rows = []

with gzip.open(expression_file, "rt") as f:
    reader = csv.reader(f, delimiter="\t", quotechar='"')
    inside_table = False

    for row in reader:
        if row and row[0] == "!series_matrix_table_begin":
            inside_table = True
            continue

        if row and row[0] == "!series_matrix_table_end":
            break

        if inside_table and row and row[0] == "ID_REF":
            sample_ids = row[1:]

        elif inside_table and row and row[0] in probes.values():
            rows.append(row)

df = pd.DataFrame(rows, columns=["Probe"] + sample_ids)

reverse_mapping = {v: k for k, v in probes.items()}
df.insert(1, "Gene", df["Probe"].map(reverse_mapping))

for col in sample_ids:
    df[col] = pd.to_numeric(df[col], errors="coerce")

print("\nSix kinase expression values:\n")
print(df.to_string(index=False))

df.to_csv(
    "results/GSE86839_kinase_expression_values.csv",
    index=False
)

print("\nSaved to results/GSE86839_kinase_expression_values.csv")

