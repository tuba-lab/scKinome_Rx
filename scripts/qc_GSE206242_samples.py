
from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt

# Project root
ROOT = Path(__file__).resolve().parent.parent

# Input and output paths
input_file = ROOT / "results" / "GSE206242_gene_count_matrix.csv"
output_dir = ROOT / "results" / "GSE206242_QC"

output_dir.mkdir(parents=True, exist_ok=True)

# Load raw count matrix
counts = pd.read_csv(input_file, index_col=0)

# Calculate sample-level QC metrics
qc = pd.DataFrame({
    "Sample": counts.columns,
    "Total_Counts": counts.sum(axis=0).values,
    "Detected_Genes": (counts > 0).sum(axis=0).values,
    "Zero_Count_Genes": (counts == 0).sum(axis=0).values,
    "Mean_Count": counts.mean(axis=0).values,
    "Median_Count": counts.median(axis=0).values
})

print("\nGSE206242 SAMPLE QC")
print(qc.to_string(index=False))

# Save QC table
qc.to_csv(output_dir / "GSE206242_sample_QC.csv", index=False)

# Plot 1: Library sizes
plt.figure(figsize=(9, 5))
plt.bar(qc["Sample"], qc["Total_Counts"])
plt.ylabel("Total raw counts")
plt.title("GSE206242 Library Sizes")
plt.xticks(rotation=25, ha="right")
plt.tight_layout()
plt.savefig(output_dir / "GSE206242_library_sizes.png", dpi=300)
plt.close()

# Plot 2: Detected genes
plt.figure(figsize=(9, 5))
plt.bar(qc["Sample"], qc["Detected_Genes"])
plt.ylabel("Number of detected genes")
plt.title("GSE206242 Detected Genes per Sample")
plt.xticks(rotation=25, ha="right")
plt.tight_layout()
plt.savefig(output_dir / "GSE206242_detected_genes.png", dpi=300)
plt.close()

print("\nQC report saved successfully:")
print(output_dir)
