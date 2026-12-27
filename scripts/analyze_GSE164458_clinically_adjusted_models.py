
from pathlib import Path
import warnings

import numpy as np
import pandas as pd
import statsmodels.api as sm
import statsmodels.formula.api as smf
from scipy.stats import chi2
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings("ignore", category=RuntimeWarning)

# ---------------------------------------------------------
# 1. PATHS AND SETTINGS
# ---------------------------------------------------------

ROOT = Path(__file__).resolve().parents[1]

INPUT_FILE = (
    ROOT
    / "results"
    / "GSE164458_Nine_Gene_Analysis"
    / "GSE164458_nine_gene_expression.csv"
)

OUTPUT_DIR = (
    ROOT
    / "results"
    / "GSE164458_Nine_Gene_Analysis"
    / "Clinical_Adjusted_Analysis"
)

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

GENES = ["CDK4", "LYN"]

CLINICAL_CATEGORICAL = [
    "treatment_arm",
    "pretreatment_lymphnode_stage",
    "ac_planned_schedule",
    "smoking_history",
    "ecog_ps_baseline",
]

# ---------------------------------------------------------
# 2. LOAD AND PREPARE DATA
# ---------------------------------------------------------

print("=" * 65)
print("CLINICALLY ADJUSTED CDK4-LYN ANALYSIS")
print("=" * 65)

df = pd.read_csv(INPUT_FILE)

# Harmonize column names used in earlier analysis scripts.
rename_map = {
    "pathologic_complete_response": "response",
    "planned_arm_code": "treatment_arm",
}

df = df.rename(columns=rename_map)

required = [
    "response",
    "treatment_arm",
    "pretreatment_lymphnode_stage",
    "ac_planned_schedule",
    "smoking_history",
    "ecog_ps_baseline",
    *GENES,
]

missing_columns = [c for c in required if c not in df.columns]

if missing_columns:
    raise ValueError(f"Missing required columns: {missing_columns}")

# Keep only the variables required for this analysis.
analysis = df[required].copy()

# Outcome: residual disease = 1, pathological complete response = 0.
analysis["RD_binary"] = (
    analysis["response"].astype(str).str.strip().str.upper()
    .map({"RD": 1, "PCR": 0})
)

if analysis["RD_binary"].isna().any():
    raise ValueError("Unexpected or missing response labels.")

# Treat clinical variables as categorical.
for col in CLINICAL_CATEGORICAL:
    analysis[col] = analysis[col].astype(str).str.strip()

# Convert gene expression to numeric.
for gene in GENES:
    analysis[gene] = pd.to_numeric(
        analysis[gene], errors="coerce"
    )

if analysis.isna().any().any():
    print("\nMissing values detected:")
    print(analysis.isna().sum())
    raise ValueError(
        "Missing values found. Inspect before proceeding; "
        "this script intentionally does not silently drop patients."
    )

# Standardize gene expression.
# Odds ratios will represent a one-standard-deviation increase.
for gene in GENES:
    sd = analysis[gene].std(ddof=0)

    if sd == 0:
        raise ValueError(f"{gene} has zero variance.")

    analysis[f"{gene}_z"] = (
        analysis[gene] - analysis[gene].mean()
    ) / sd

print(f"\nPatients included: {len(analysis)}")
print("\nResponse distribution:")
print(analysis["response"].value_counts())

print("\nTreatment arm distribution:")
print(analysis["treatment_arm"].value_counts())

print("\nClinical covariates:")
for col in CLINICAL_CATEGORICAL:
    print(f"\n{col}")
    print(analysis[col].value_counts())

# ---------------------------------------------------------
# 3. DEFINE MODEL FORMULAS
# ---------------------------------------------------------

clinical_terms = (
    "C(treatment_arm)"
    " + C(pretreatment_lymphnode_stage)"
    " + C(ac_planned_schedule)"
    " + C(smoking_history)"
    " + C(ecog_ps_baseline)"
)

formula_clinical = f"RD_binary ~ {clinical_terms}"

formula_cdk4 = (
    f"RD_binary ~ {clinical_terms} + CDK4_z"
)

formula_lyn = (
    f"RD_binary ~ {clinical_terms} + LYN_z"
)

formula_both = (
    f"RD_binary ~ {clinical_terms} + CDK4_z + LYN_z"
)

formulas = {
    "M1_Clinical_only": formula_clinical,
    "M2_Clinical_plus_CDK4": formula_cdk4,
    "M3_Clinical_plus_LYN": formula_lyn,
    "M4_Clinical_plus_CDK4_LYN": formula_both,
}

# ---------------------------------------------------------
# 4. FIT LOGISTIC REGRESSION MODELS
# ---------------------------------------------------------

models = {}
model_summary_rows = []

print("\n" + "=" * 65)
print("FITTING LOGISTIC REGRESSION MODELS")
print("=" * 65)

for name, formula in formulas.items():

    print(f"\nFitting {name} ...")

    model = smf.glm(
        formula=formula,
        data=analysis,
        family=sm.families.Binomial(),
    ).fit()

    models[name] = model

    model_summary_rows.append({
        "Model": name,
        "N": int(model.nobs),
        "AIC": model.aic,
        "Log_Likelihood": model.llf,
        "Deviance": model.deviance,
        "Number_of_parameters": len(model.params),
    })

    print(f"AIC: {model.aic:.4f}")
    print(f"Log likelihood: {model.llf:.4f}")

model_summary = pd.DataFrame(model_summary_rows)

model_summary.to_csv(
    OUTPUT_DIR / "clinical_adjusted_model_summary.csv",
    index=False,
)

# ---------------------------------------------------------
# 5. EXTRACT ODDS RATIOS AND CONFIDENCE INTERVALS
# ---------------------------------------------------------

def extract_coefficients(model, model_name):

    ci = model.conf_int()

    rows = []

    for term in model.params.index:

        beta = model.params[term]
        p_value = model.pvalues[term]

        lower = ci.loc[term, 0]
        upper = ci.loc[term, 1]

        rows.append({
            "Model": model_name,
            "Variable": term,
            "Coefficient": beta,
            "Odds_Ratio": np.exp(beta),
            "CI_95_Lower": np.exp(lower),
            "CI_95_Upper": np.exp(upper),
            "P_value": p_value,
        })

    return rows


coefficient_rows = []

for name, model in models.items():
    coefficient_rows.extend(
        extract_coefficients(model, name)
    )

coefficients = pd.DataFrame(coefficient_rows)

# Correct the two primary gene tests from the combined model.
primary_gene_results = coefficients[
    (coefficients["Model"] == "M4_Clinical_plus_CDK4_LYN")
    & (coefficients["Variable"].isin(["CDK4_z", "LYN_z"]))
].copy()

primary_gene_results["FDR"] = multipletests(
    primary_gene_results["P_value"],
    method="fdr_bh",
)[1]

primary_gene_results.to_csv(
    OUTPUT_DIR / "primary_adjusted_gene_associations.csv",
    index=False,
)

coefficients.to_csv(
    OUTPUT_DIR / "all_model_coefficients.csv",
    index=False,
)

# ---------------------------------------------------------
# 6. LIKELIHOOD-RATIO TESTS
# ---------------------------------------------------------

comparisons = [
    (
        "CDK4_added_to_clinical_model",
        "M1_Clinical_only",
        "M2_Clinical_plus_CDK4",
    ),
    (
        "LYN_added_to_clinical_model",
        "M1_Clinical_only",
        "M3_Clinical_plus_LYN",
    ),
    (
        "CDK4_and_LYN_added_to_clinical_model",
        "M1_Clinical_only",
        "M4_Clinical_plus_CDK4_LYN",
    ),
    (
        "LYN_added_after_CDK4",
        "M2_Clinical_plus_CDK4",
        "M4_Clinical_plus_CDK4_LYN",
    ),
    (
        "CDK4_added_after_LYN",
        "M3_Clinical_plus_LYN",
        "M4_Clinical_plus_CDK4_LYN",
    ),
]

lrt_rows = []

for comparison, reduced_name, full_name in comparisons:

    reduced = models[reduced_name]
    full = models[full_name]

    lr_stat = max(
        0,
        2 * (full.llf - reduced.llf)
    )

    df_diff = len(full.params) - len(reduced.params)

    p_value = chi2.sf(lr_stat, df_diff)

    lrt_rows.append({
        "Comparison": comparison,
        "Reduced_Model": reduced_name,
        "Full_Model": full_name,
        "LR_Statistic": lr_stat,
        "Degrees_of_Freedom": df_diff,
        "P_value": p_value,
        "AIC_Reduced": reduced.aic,
        "AIC_Full": full.aic,
    })

lrt_results = pd.DataFrame(lrt_rows)

# Primary planned comparisons: three additions to the clinical model.
primary_mask = lrt_results["Comparison"].isin([
    "CDK4_added_to_clinical_model",
    "LYN_added_to_clinical_model",
    "CDK4_and_LYN_added_to_clinical_model",
])

lrt_results["FDR"] = np.nan

lrt_results.loc[primary_mask, "FDR"] = multipletests(
    lrt_results.loc[primary_mask, "P_value"],
    method="fdr_bh",
)[1]

lrt_results.to_csv(
    OUTPUT_DIR / "clinical_adjusted_likelihood_ratio_tests.csv",
    index=False,
)

# ---------------------------------------------------------
# 7. SAVE MODEL DIAGNOSTICS
# ---------------------------------------------------------

diagnostic_rows = []

for name, model in models.items():

    diagnostic_rows.append({
        "Model": name,
        "N": int(model.nobs),
        "AIC": model.aic,
        "BIC_deviance_based": model.bic,
        "Deviance": model.deviance,
        "Pearson_chi_square": model.pearson_chi2,
        "Residual_df": model.df_resid,
        "Converged": model.converged,
    })

pd.DataFrame(diagnostic_rows).to_csv(
    OUTPUT_DIR / "clinical_adjusted_model_diagnostics.csv",
    index=False,
)

# ---------------------------------------------------------
# 8. SAVE ANALYSIS DATA AND PRINT RESULTS
# ---------------------------------------------------------

analysis.to_csv(
    OUTPUT_DIR / "clinical_adjusted_analysis_dataset.csv",
    index=False,
)

print("\n" + "=" * 65)
print("MODEL COMPARISON")
print("=" * 65)

print(model_summary.to_string(index=False))

print("\n" + "=" * 65)
print("PRIMARY ADJUSTED GENE ASSOCIATIONS")
print("=" * 65)

print(
    primary_gene_results[
        [
            "Variable",
            "Odds_Ratio",
            "CI_95_Lower",
            "CI_95_Upper",
            "P_value",
            "FDR",
        ]
    ].to_string(index=False)
)

print("\n" + "=" * 65)
print("LIKELIHOOD-RATIO TESTS")
print("=" * 65)

print(lrt_results.to_string(index=False))

print("\n" + "=" * 65)
print("ANALYSIS COMPLETED")
print("=" * 65)

print(f"\nResults saved in:\n{OUTPUT_DIR}")
