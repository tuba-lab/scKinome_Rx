
import gzip
import glob
import os
import pandas as pd

raw_folder = "data/GSE90564_RAW"
metadata_file = "results/GSE90564_sample_metadata_clean.csv"

matrix_output = "results/GSE90564_expression_matrix.csv"
annotation_output = "results/GSE90564_probe_annotation.csv"

metadata = pd.read_csv(metadata_file)
metadata["GEO_ID"] = (
    metadata["GEO_ID"].astype(str).str.strip().str.strip('"')
)

raw_files = glob.glob(os.path.join(raw_folder, "GSM*.txt.gz"))

expression_data = {}
reference_annotation = None

for file_path in raw_files:

    filename = os.path.basename(file_path)
    geo_id = filename.split("_")[0]

    print("Processing:", filename)

    with gzip.open(file_path, "rt", encoding="utf-8") as f:
        lines = f.readlines()

    start = next(
        i for i, line in enumerate(lines)
        if line.startswith("FEATURES")
    )

    columns = lines[start].rstrip("\n").split("\t")[1:]
    records = []

    for line in lines[start + 1:]:
        parts = line.rstrip("\n").split("\t")

        if not parts or parts[0] != "DATA":
            break

        records.append(parts[1:])

    df = pd.DataFrame(records, columns=columns)

    required = [
        "FeatureNum",
        "ProbeName",
        "SystematicName",
        "ControlType",
        "gProcessedSignal"
    ]

    for column in required:
        if column not in df.columns:
            raise ValueError(
                f"{column} missing in {filename}"
            )

    df["FeatureNum"] = pd.to_numeric(
        df["FeatureNum"], errors="raise"
    ).astype(int)

    if df["FeatureNum"].duplicated().any():
        raise ValueError(
            f"Duplicate FeatureNum values in {filename}"
        )

    annotation = df[
        ["FeatureNum", "ProbeName",
         "SystematicName", "ControlType"]
    ].copy()

    annotation = annotation.set_index("FeatureNum")

    if reference_annotation is None:
        reference_annotation = annotation
    else:
        if not annotation.equals(reference_annotation):
            raise ValueError(
                f"Feature annotation differs in {filename}"
            )

    signal = pd.to_numeric(
        df["gProcessedSignal"],
        errors="coerce"
    )

    expression_data[geo_id] = pd.Series(
        signal.values,
        index=df["FeatureNum"]
    )

expression_matrix = pd.DataFrame(expression_data)

sample_order = metadata["GEO_ID"].tolist()

if set(expression_matrix.columns) != set(sample_order):
    raise ValueError(
        "Expression samples do not match metadata IDs"
    )

expression_matrix = expression_matrix[sample_order]

if not expression_matrix.index.equals(
    reference_annotation.index
):
    raise ValueError("Feature order does not match annotation")

expression_matrix.index.name = "FeatureNum"

expression_matrix.to_csv(matrix_output)
reference_annotation.to_csv(annotation_output)

print("\nEXPRESSION MATRIX SUMMARY")
print("=" * 50)
print("Features:", expression_matrix.shape[0])
print("Samples:", expression_matrix.shape[1])
print("Missing values:", expression_matrix.isna().sum().sum())
print("Duplicate feature IDs:",
      expression_matrix.index.duplicated().sum())
print("Unique ProbeNames:",
      reference_annotation["ProbeName"].nunique())
print("Saved matrix:", matrix_output)
print("Saved annotation:", annotation_output)

