
import gzip
import pandas as pd
import csv

annotation_file = "data/GPL16686_Gemma_annotation.tsv.txt"
expression_file = "data/GSE86839_series_matrix.txt.gz"

# Load annotation file
annotation = pd.read_csv(
    annotation_file,
    sep="\t",
    comment="#",
    dtype=str
)

annotation_ids = set(
    annotation["ElementName"].dropna().str.strip()
)

# Extract actual probe IDs from expression matrix
expression_ids = set()

with gzip.open(expression_file, "rt") as f:
    reader = csv.reader(f, delimiter="\t", quotechar='"')
    inside_table = False

    for row in reader:
        if row and row[0] == "!series_matrix_table_begin":
            inside_table = True
            continue

        if row and row[0] == "!series_matrix_table_end":
            break

        if inside_table:
            if row and row[0] != "ID_REF":
                expression_ids.add(row[0].strip())

# Compare IDs
matched = expression_ids & annotation_ids

print("Expression probe IDs:", len(expression_ids))
print("Annotation probe IDs:", len(annotation_ids))
print("Matching IDs:", len(matched))
print("Unmatched expression IDs:", len(expression_ids - annotation_ids))

if expression_ids:
    print("Annotation coverage: {:.2f}%".format(
        len(matched) / len(expression_ids) * 100
    ))
