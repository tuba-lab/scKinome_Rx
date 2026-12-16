
from pathlib import Path
import pandas as pd
import numpy as np
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests
import statsmodels.api as sm
import statsmodels.formula.api as smf

ROOT = Path.cwd()
RESULTS = ROOT / "results"

INPUT = RESULTS / "GSE164458_frozen_six_gene_expression.csv"

GENES = ["CDK4", "DUSP4", "JUN", "CDK6", "DUSP1", "FOS"]

if not INPUT.exists():
    raise FileNotFoundError(f"Input file not found: {INPUT}")

df = pd.read_csv(INPUT)

required = [
    "pathologic_complete_response",
    "planned_arm_code",
    *GENES,
]
missing = [col for col in required if col not in df.columns]

if missing:
    raise ValueError(
        f"Missing columns: {missing}\n"
        f"Available columns: {df.columns.tolist()}"
    )

df = df[
    df["pathologic_complete_response"].isin(["pCR", "RD"])
].copy()

df["response_RD"] = (
    df["pathologic_complete_response"] == "RD"
).astype(int)

# Ensure gene expression values are numeric.
for gene in GENES:
    df[gene] = pd.to_numeric(df[gene], errors="coerce")

# --------------------------------------------------
# 1. Descriptive comparison: pCR versus RD
# --------------------------------------------------
descriptive = []

for gene in GENES:
    pcr = df.loc[
        df["pathologic_complete_response"] == "pCR", gene
    ].dropna()

    rd = df.loc[
        df["pathologic_complete_response"] == "RD", gene
    ].dropna()

    if len(pcr) == 0 or len(rd) == 0:
        p_value = np.nan
    else:
        p_value = mannwhitneyu(
            rd, pcr, alternative="two-sided"
        ).pvalue

    descriptive.append({
        "gene": gene,
        "pCR_n": len(pcr),
        "RD_n": len(rd),
        "pCR_mean": pcr.mean(),
        "RD_mean": rd.mean(),
        "RD_minus_pCR_mean": rd.mean() - pcr.mean(),
        "mann_whitney_p": p_value,
    })

desc = pd.DataFrame(descriptive)

valid = desc["mann_whitney_p"].notna()
desc["mann_whitney_FDR"] = np.nan

if valid.any():
    desc.loc[valid, "mann_whitney_FDR"] = multipletests(
        desc.loc[valid, "mann_whitney_p"],
        method="fdr_bh",
    )[1]

desc.to_csv(
    RESULTS / "frozen_six_gene_response_comparison.csv",
    index=False,
)

# --------------------------------------------------
# 2. Arm-adjusted logistic regression
# Outcome: RD = 1, pCR = 0
# Each gene is tested separately.
# --------------------------------------------------
adjusted = []

for gene in GENES:
    sub = df[
        [gene, "response_RD", "planned_arm_code"]
    ].dropna().copy()

    sub["planned_arm_code"] = (
        sub["planned_arm_code"].astype(str)
    )

    try:
        model = smf.glm(
            formula=(
                f'response_RD ~ Q("{gene}") '
                '+ C(planned_arm_code)'
            ),
            data=sub,
            family=sm.families.Binomial(),
        ).fit(cov_type="HC3")

        term = f'Q("{gene}")'
        beta = model.params[term]
        ci_low, ci_high = model.conf_int().loc[term]

        adjusted.append({
            "gene": gene,
            "n_patients": int(model.nobs),
            "odds_ratio_per_expression_unit": np.exp(beta),
            "CI95_low": np.exp(ci_low),
            "CI95_high": np.exp(ci_high),
            "raw_p": model.pvalues[term],
            "model_converged": model.converged,
        })

    except Exception as exc:
        adjusted.append({
            "gene": gene,
            "n_patients": len(sub),
            "odds_ratio_per_expression_unit": np.nan,
            "CI95_low": np.nan,
            "CI95_high": np.nan,
            "raw_p": np.nan,
            "model_converged": False,
            "error": str(exc),
        })

adj = pd.DataFrame(adjusted)
adj["FDR_across_six_genes"] = np.nan

valid = adj["raw_p"].notna()

if valid.any():
    adj.loc[valid, "FDR_across_six_genes"] = multipletests(
        adj.loc[valid, "raw_p"],
        method="fdr_bh",
    )[1]

adj.to_csv(
    RESULTS / "frozen_six_gene_arm_adjusted_results.csv",
    index=False,
)

print("\n=== RESPONSE COMPARISON ===")
print(desc.round(5).to_string(index=False))

print("\n=== ARM-ADJUSTED LOGISTIC REGRESSION ===")
print(adj.round(5).to_string(index=False))

print("\nSaved files:")
print(RESULTS / "frozen_six_gene_response_comparison.csv")
print(RESULTS / "frozen_six_gene_arm_adjusted_results.csv")

print(
    "\nInterpretation: RD is coded as 1 and pCR as 0. "
    "An odds ratio above 1 indicates higher odds of residual "
    "disease per one-unit increase in expression; below 1 "
    "indicates lower odds. These are associations, not proof "
    "of causation or clinical predictive utility."
)
