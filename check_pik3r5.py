
import gzip
import re
import pandas as pd

gtf_file = "data/gencode.v50.annotation.gtf.gz"
mapping_file = "results/gencode_paclitaxel_gene_mapping.csv"

# Check whether PIK3R5 exists in GENCODE
print("Checking GENCODE...")

found_in_gtf = []

with gzip.open(gtf_file, "rt") as f:
    for line in f:
        if line.startswith("#"):
            continue

        fields = line.rstrip("\n").split("\t")

        if len(fields) < 9 or fields[2] != "gene":
            continue

        name = re.search(r'gene_name "([^"]+)"', fields[8])
        gene_id = re.search(r'gene_id "([^"]+)"', fields[8])

        if name and name.group(1) == "PIK3R5":
            found_in_gtf.append(gene_id.group(1))

print("PIK3R5 Ensembl ID(s) in GENCODE:", found_in_gtf)

# Check whether the gene occurs in the Paclitaxel mapping
df = pd.read_csv(mapping_file)

print("\nChecking Paclitaxel dataset...")

result = df[df["gene_symbol"] == "PIK3R5"]

if len(result):
    print(result.to_string(index=False))
else:
    print("PIK3R5 is not present in the mapped Paclitaxel genes.")

