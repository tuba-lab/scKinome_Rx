
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests
import statsmodels.formula.api as smf

# --------------------------------------------------
# PATHS AND SETTINGS
# --------------------------------------------------

ROOT = Path(__file__).resolve().parents[1]

INPUT_FILE = (
    ROOT / "results" / "GSE164458_Nine_Gene_Analysis"
    / "GSE164458_nine_gene_expression.csv"
)

OUTPUT_DIR = ROOT / "results" / "GSE164458_Nine_Gene_Analysis"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

GENES = [
    "CDK4", "DUSP4", "JUN",
    "CDK6", "DUSP1", "FOS",
    "LYN", "MAP3K8", "PLK2"
]

OUTCOME = "pathologic_complete_response"
ARM = "planned_arm_code"

# RD = 1, pCR = 0
# Therefore OR > 1 indicates association with RD.
# --------------------------------------------------
# 1. LOAD DATA
# --------------------------------------------------

print("\nLoading nine-gene clinical dataset...")

df = pd.read_csv(INPUT_FILE)

df[OUTCOME] = df[OUTCOME].astype(str).str.strip()
df[ARM] = df[ARM].astype(str).str.strip()

df = df[df[OUTCOME].isin(["RD", "pCR"])].copy()
df["RD_binary"] = (df[OUTCOME] == "RD").astype(int)

print("Patients:", len(df))
print("\nResponse distribution:")
print(df[OUTCOME].value_counts())

print("\nTreatment arm distribution:")
print(df[ARM].value_counts())

# --------------------------------------------------
# 2. MANN-WHITNEY TESTS
# --------------------------------------------------

print("\nRunning gene-wise expression comparisons...")

comparison_results = []

for gene in GENES:

    rd = pd.to_numeric(
        df.loc[df["RD_binary"] == 1, gene],
        errors="coerce"
    ).dropna()

    pcr = pd.to_numeric(
        df.loc[df["RD_binary"] == 0, gene],
        errors="coerce"
    ).dropna()

    statistic, pvalue = mannwhitneyu(
        rd, pcr, alternative="two-sided"
    )

    comparison_results.append({
        "Gene": gene,
        "RD_n": len(rd),
        "pCR_n": len(pcr),
        "RD_mean": rd.mean(),
        "pCR_mean": pcr.mean(),
        "RD_median": rd.median(),
        "pCR_median": pcr.median(),
        "Mean_difference_RD_minus_pCR": rd.mean() - pcr.mean(),
        "Mann_Whitney_U": statistic,
        "P_value": pvalue
    })

comparison = pd.DataFrame(comparison_results)

comparison["FDR"] = multipletests(
    comparison["P_value"],
    method="fdr_bh"
)[1]

comparison["Significant_FDR_0.05"] = (
    comparison["FDR"] < 0.05
)

comparison = comparison.sort_values("FDR")

comparison.to_csv(
    OUTPUT_DIR / "nine_gene_response_comparison.csv",
    index=False
)

# --------------------------------------------------
# 3. TREATMENT-ARM-ADJUSTED LOGISTIC REGRESSION
# --------------------------------------------------

print("\nRunning treatment-arm-adjusted logistic regression...")

adjusted_results = []

for gene in GENES:

    temp = df[[gene, "RD_binary", ARM]].copy()

    temp[gene] = pd.to_numeric(
        temp[gene], errors="coerce"
    )

    temp = temp.dropna()

    # Standardize gene expression.
    # OR is therefore per 1 SD increase.
    sd = temp[gene].std()

    if sd == 0 or pd.isna(sd):
        print(f"Skipping {gene}: zero or invalid variance.")
        continue

    temp["gene_z"] = (
        temp[gene] - temp[gene].mean()
    ) / sd

    try:
        model = smf.logit(
            f"RD_binary ~ gene_z + C({ARM})",
            data=temp
        ).fit(disp=False, maxiter=200)

        beta = model.params["gene_z"]
        ci_low, ci_high = model.conf_int().loc["gene_z"]

        adjusted_results.append({
            "Gene": gene,
            "N": len(temp),
            "OR_per_SD": np.exp(beta),
            "CI_95_lower": np.exp(ci_low),
            "CI_95_upper": np.exp(ci_high),
            "P_value": model.pvalues["gene_z"],
            "Converged": model.mle_retvals.get(
                "converged", False
            )
        })

        print(
            f"{gene}: OR={np.exp(beta):.3f}, "
            f"p={model.pvalues['gene_z']:.5g}"
        )

    except Exception as error:
        print(f"Model failed for {gene}: {error}")

        adjusted_results.append({
            "Gene": gene,
            "N": len(temp),
            "OR_per_SD": np.nan,
            "CI_95_lower": np.nan,
            "CI_95_upper": np.nan,
            "P_value": np.nan,
            "Converged": False
        })

adjusted = pd.DataFrame(adjusted_results)

valid = adjusted["P_value"].notna()

adjusted["FDR"] = np.nan

if valid.any():
    adjusted.loc[valid, "FDR"] = multipletests(
        adjusted.loc[valid, "P_value"],
        method="fdr_bh"
    )[1]

adjusted["Significant_FDR_0.05"] = (
    adjusted["FDR"] < 0.05
)

adjusted = adjusted.sort_values("FDR", na_position="last")

adjusted.to_csv(
    OUTPUT_DIR / "nine_gene_arm_adjusted_results.csv",
    index=False
)

# --------------------------------------------------
# 4. FINAL SUMMARY
# --------------------------------------------------

print("\n" + "=" * 60)
print("NINE-GENE CLINICAL ANALYSIS COMPLETED")
print("=" * 60)

print("\nGENE EXPRESSION COMPARISON:")
print(
    comparison[
        ["Gene", "RD_mean", "pCR_mean", "P_value", "FDR"]
    ].to_string(index=False)
)

print("\nTREATMENT-ARM-ADJUSTED RESULTS:")
print(
    adjusted[
        ["Gene", "OR_per_SD", "CI_95_lower",
         "CI_95_upper", "P_value", "FDR"]
    ].to_string(index=False)
)

print("\nOutput files:")
print(OUTPUT_DIR / "nine_gene_response_comparison.csv")
print(OUTPUT_DIR / "nine_gene_arm_adjusted_results.csv")

print("\nInterpretation:")
print("OR > 1: Higher expression associated with RD.")
print("OR < 1: Higher expression associated with pCR.")
print("FDR < 0.05: Statistically significant after correction.")
