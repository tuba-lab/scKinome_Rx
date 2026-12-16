
import gzip

file_path = "data/GSE90564_series_matrix.txt.gz"

keywords = [
    "!Sample_data_processing",
    "!Sample_description",
    "!Series_summary",
    "!Series_overall_design",
    "!Series_supplementary_file",
    "!Series_platform_id",
]

print("Checking GSE90564 processing information...\n")

with gzip.open(file_path, "rt", encoding="utf-8") as f:
    for line in f:
        if "!series_matrix_table_begin" in line:
            break

        if any(keyword in line for keyword in keywords):
            print(line.strip())

print("\nInspection completed.")
