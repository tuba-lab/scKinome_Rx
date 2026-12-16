
import pandas as pd
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests
from pathlib import Path

input_file = "results/GSE164458_candidate_expression_with_metadata.csv"
output_file = "results/GSE164458_gene_response_comparison.csv"

df = pd.read_csv(input_file)

genes = [
    "CDK4", "CDK6", "ABL2", "AKT2", "AKT3",
    "PIK3CA", "PIK3R3", "MTOR", "MAPK6", "MAPK7",
    "MAPK13", "MAPK15", "CDK9", "CDK12",
    "CDK16", "CDK18", "CDK19"
]

results = []

for gene in genes:
    rd = df.loc[
        df["pathologic_complete_response"] == "RD", gene
    ].dropna()

    pcr = df.loc[
        df["pathologic_complete_response"] == "pCR", gene
    ].dropna()

    stat, p_value = mannwhitneyu(
        rd, pcr, alternative="two-sided"
    )

    results.append({
        "gene": gene,
        "RD_n": len(rd),
        "pCR_n": len(pcr),
        "RD_mean": rd.mean(),
        "pCR_mean": pcr.mean(),
        "RD_median": rd.median(),
        "pCR_median": pcr.median(),
        "mean_difference_RD_minus_pCR": rd.mean() - pcr.mean(),
        "p_value": p_value
    })

result_df = pd.DataFrame(results)

result_df["adjusted_p_value"] = multipletests(
    result_df["p_value"], method="fdr_bh"
)[1]

result_df = result_df.sort_values("adjusted_p_value")

Path("results").mkdir(exist_ok=True)
result_df.to_csv(output_file, index=False)

print("Clinical gene-expression comparison completed.")
print("\nTop genes by adjusted p-value:")
print(result_df.to_string(index=False))
print(f"\nSaved: {output_file}")
