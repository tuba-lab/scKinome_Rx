
import gzip
import re
from pathlib import Path

import numpy as np
import pandas as pd
import pybigtools

# --------------------------------------------------
# 1. FILE PATHS
# --------------------------------------------------

DATA_DIR = Path("data/chipseq")
RESULTS_DIR = Path("results/chipseq")
RESULTS_DIR.mkdir(parents=True, exist_ok=True)

GTF_FILE = DATA_DIR / "gencode.v19.annotation.gtf.gz"

PARENTAL_FILE = DATA_DIR / "GSM4977487_FC-IBC02_Parental_Vehicle.bw"

RESISTANT_FILE = DATA_DIR / "GSM4977492_FC-IBC02_Paclitaxel-Resistant_Vehicle.bw"

# --------------------------------------------------
# 2. CANDIDATE KINASE GENES
# --------------------------------------------------

candidate_genes = [
    "CDK4", "CDK6", "CDK5", "CDK9", "CDK12",
    "ABL2", "AKT2", "AKT3", "MAPK13", "MAPK15",
    "PIK3C2A", "EGFR", "ERBB2", "MTOR", "BRAF",
    "RAF1", "JAK1", "JAK2", "SRC"
]

WINDOW_SIZE = 2000  # 2 kb upstream and downstream of TSS

# --------------------------------------------------
# 3. CHECK FILES
# --------------------------------------------------

for path in [GTF_FILE, PARENTAL_FILE, RESISTANT_FILE]:
    if not path.exists():
        raise FileNotFoundError(f"File not found: {path}")

print("All input files found.")

# --------------------------------------------------
# 4. PARSE GENCODE GTF AND GET GENE COORDINATES
# --------------------------------------------------

def parse_attributes(attribute_text):
    attributes = {}

    for match in re.finditer(r'(\S+)\s+"([^"]+)"', attribute_text):
        attributes[match.group(1)] = match.group(2)

    return attributes


gene_records = []

print("\nReading hg19 gene annotation...")

with gzip.open(GTF_FILE, "rt") as handle:

    for line in handle:

        if line.startswith("#"):
            continue

        fields = line.rstrip("\n").split("\t")

        if len(fields) != 9:
            continue

        chromosome, source, feature, start, end, score, strand, phase, attributes_text = fields

        if feature != "gene":
            continue

        attributes = parse_attributes(attributes_text)

        gene_name = attributes.get("gene_name")
        gene_id = attributes.get("gene_id")
        gene_type = attributes.get("gene_type", "")

        if gene_name not in candidate_genes:
            continue

        if gene_type != "protein_coding":
            continue

        start = int(start)
        end = int(end)

        # GTF is 1-based inclusive.
        # Convert TSS to 0-based BigWig coordinates.
        if strand == "+":
            tss = start - 1
        elif strand == "-":
            tss = end - 1
        else:
            continue

        gene_records.append({
            "gene": gene_name,
            "gene_id": gene_id,
            "chromosome": chromosome,
            "start_gtf": start,
            "end_gtf": end,
            "strand": strand,
            "tss": tss
        })


genes_df = pd.DataFrame(gene_records)

if genes_df.empty:
    raise ValueError(
        "No candidate genes found. Check that the annotation is GENCODE v19 hg19."
    )

# Report missing genes
found_genes = set(genes_df["gene"])
missing_genes = sorted(set(candidate_genes) - found_genes)

print("Candidate genes found:", len(found_genes), "of", len(candidate_genes))

if missing_genes:
    print("Genes not found:", missing_genes)

# Save gene coordinates
genes_df.to_csv(
    RESULTS_DIR / "hg19_candidate_gene_coordinates.csv",
    index=False
)

# --------------------------------------------------
# 5. OPEN BIGWIG FILES
# --------------------------------------------------

print("\nOpening parental and resistant BigWig files...")

parental_bw = pybigtools.open(str(PARENTAL_FILE))
resistant_bw = pybigtools.open(str(RESISTANT_FILE))

parental_chroms = parental_bw.chroms()
resistant_chroms = resistant_bw.chroms()

if parental_chroms != resistant_chroms:
    raise ValueError("The two BigWig files have different chromosome coordinates.")

print("Chromosome coordinates match.")

# --------------------------------------------------
# 6. FUNCTION TO CALCULATE REGIONAL SIGNAL
# --------------------------------------------------

def calculate_signal(bigwig, chromosome, start, end):

    if chromosome not in bigwig.chroms():
        return np.nan, np.nan

    chromosome_length = bigwig.chroms(chromosome)

    start = max(0, start)
    end = min(chromosome_length, end)

    if start >= end:
        return np.nan, np.nan

    # Mean signal across the complete window.
    # Uncovered bases are treated as zero.
    mean_values = bigwig.values(
        chromosome,
        start,
        end,
        bins=1,
        summary="mean",
        exact=True,
        uncovered=0.0
    )

    max_values = bigwig.values(
        chromosome,
        start,
        end,
        bins=1,
        summary="max",
        exact=True,
        uncovered=0.0
    )

    mean_signal = float(mean_values[0])
    max_signal = float(max_values[0])

    return mean_signal, max_signal


# --------------------------------------------------
# 7. COMPARE SIGNAL AROUND EACH GENE TSS
# --------------------------------------------------

results = []

print("\nCalculating pSTAT3 signal around candidate genes...")

for _, row in genes_df.iterrows():

    gene = row["gene"]
    chromosome = row["chromosome"]
    tss = int(row["tss"])

    region_start = max(0, tss - WINDOW_SIZE)
    region_end = min(
        parental_chroms.get(chromosome, 0),
        tss + WINDOW_SIZE
    )

    if chromosome not in parental_chroms:
        print("Chromosome missing:", chromosome, gene)
        continue

    parental_mean, parental_max = calculate_signal(
        parental_bw, chromosome, region_start, region_end
    )

    resistant_mean, resistant_max = calculate_signal(
        resistant_bw, chromosome, region_start, region_end
    )

    difference = resistant_mean - parental_mean

    results.append({
        "gene": gene,
        "gene_id": row["gene_id"],
        "chromosome": chromosome,
        "strand": row["strand"],
        "tss": tss,
        "region_start": region_start,
        "region_end": region_end,
        "window_size_bp": region_end - region_start,
        "parental_mean_signal": parental_mean,
        "resistant_mean_signal": resistant_mean,
        "difference_resistant_minus_parental": difference,
        "parental_max_signal": parental_max,
        "resistant_max_signal": resistant_max
    })

parental_bw.close()
resistant_bw.close()

# --------------------------------------------------
# 8. SAVE RESULTS
# --------------------------------------------------

results_df = pd.DataFrame(results)

if results_df.empty:
    raise ValueError("No genomic regions were successfully analysed.")

output_file = RESULTS_DIR / "pSTAT3_kinase_TSS_signal_comparison.csv"

results_df.to_csv(output_file, index=False)

print("\nAnalysis completed.")
print("Genes analysed:", results_df["gene"].nunique())
print("Gene records analysed:", len(results_df))
print("Results saved to:", output_file)

print("\nResults sorted by signal difference:")

print(
    results_df.sort_values(
        "difference_resistant_minus_parental",
        ascending=False
    )[
        [
            "gene",
            "parental_mean_signal",
            "resistant_mean_signal",
            "difference_resistant_minus_parental"
        ]
    ].round(5).to_string(index=False)
)

print("\nIMPORTANT:")
print("This is an exploratory comparison of pSTAT3 ChIP-seq signal.")
print("There is only one listed sample per condition.")
print("Do not interpret these differences as statistically significant.")
print("The 4 kb TSS windows are regional summaries, not confirmed binding peaks.")
