
from pathlib import Path
import warnings

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import statsmodels.api as sm
import statsmodels.formula.api as smf

from scipy.stats import chi2, norm
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings("ignore")

# ============================================================
# 1. PATHS AND SETTINGS
# ============================================================

BASE_DIR = Path(__file__).resolve().parent.parent

INPUT_FILE = (
    BASE_DIR
    / "results"
    / "GSE164458_Nine_Gene_Analysis"
    / "GSE164458_nine_gene_expression.csv"
)

OUTPUT_DIR = (
    BASE_DIR
    / "results"
    / "GSE164458_Nine_Gene_Analysis"
    / "Treatment_Interaction_Analysis"
)

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

GENES = ["CDK4", "LYN"]

REFERENCE_ARM = "A"

RESPONSE_MAP = {
    "RD": 1,
    "pCR": 0
}

print("=" * 70)
print("GSE164458 GENE-TREATMENT INTERACTION ANALYSIS")
print("=" * 70)


# ============================================================
# 2. LOAD AND PREPARE DATA
# ============================================================

print("\n[1/7] Loading clinical dataset...")

if not INPUT_FILE.exists():
    raise FileNotFoundError(
        f"Input dataset not found: {INPUT_FILE}"
    )

df = pd.read_csv(INPUT_FILE)

# Map original dataset columns.
df = df.rename(columns={
    "pathologic_complete_response": "response",
    "planned_arm_code": "treatment_arm"
})

required_columns = [
    "sample_id",
    "response",
    "treatment_arm"
] + GENES

missing_columns = [
    col for col in required_columns
    if col not in df.columns
]

if missing_columns:
    raise ValueError(
        f"Missing columns: {missing_columns}"
    )

df = df[required_columns].copy()

df = df.dropna(
    subset=["sample_id", "response", "treatment_arm"]
).copy()

# Convert clinical response.
df["response"] = (
    df["response"]
    .astype(str)
    .str.strip()
)

df["RD_binary"] = df["response"].map(RESPONSE_MAP)

if df["RD_binary"].isna().any():
    unknown = df.loc[
        df["RD_binary"].isna(),
        "response"
    ].unique()

    raise ValueError(
        f"Unexpected response labels: {unknown}"
    )

df["RD_binary"] = df["RD_binary"].astype(int)

# Convert expression values to numeric.
for gene in GENES:
    df[gene] = pd.to_numeric(
        df[gene],
        errors="coerce"
    )

df = df.dropna(subset=GENES).copy()

# Check duplicate patients.
if df["sample_id"].duplicated().any():
    raise ValueError(
        "Duplicate patient IDs found."
    )

df["treatment_arm"] = (
    df["treatment_arm"]
    .astype(str)
    .str.strip()
)

arms = sorted(df["treatment_arm"].unique())

if REFERENCE_ARM not in arms:
    raise ValueError(
        f"Reference arm {REFERENCE_ARM} not found."
    )

# Set arm A as reference category.
df["treatment_arm"] = pd.Categorical(
    df["treatment_arm"],
    categories=[REFERENCE_ARM] + [
        arm for arm in arms if arm != REFERENCE_ARM
    ]
)

# Standardize gene expression.
# One unit represents one standard deviation.
for gene in GENES:

    mean_value = df[gene].mean()
    sd_value = df[gene].std(ddof=0)

    if sd_value == 0:
        raise ValueError(
            f"{gene} has zero variance."
        )

    df[f"{gene}_z"] = (
        df[gene] - mean_value
    ) / sd_value

print(f"\nPatients included: {len(df)}")

print("\nResponse distribution:")
print(df["response"].value_counts())

print("\nTreatment arm distribution:")
print(df["treatment_arm"].value_counts())

print("\nStandardized gene expression:")
for gene in GENES:
    print(
        f"{gene}: mean={df[gene].mean():.4f}, "
        f"SD={df[gene].std():.4f}"
    )


# ============================================================
# 3. HELPER FUNCTIONS
# ============================================================

print("\n[2/7] Preparing statistical functions...")


def fit_logistic(formula, data):

    model = smf.glm(
        formula=formula,
        data=data,
        family=sm.families.Binomial()
    )

    result = model.fit()

    if not result.converged:
        raise RuntimeError(
            f"Model did not converge: {formula}"
        )

    return result


def likelihood_ratio_test(
    reduced_model,
    full_model,
    comparison_name
):

    lr_statistic = (
        2 * (full_model.llf - reduced_model.llf)
    )

    df_difference = int(
        round(
            full_model.df_model - reduced_model.df_model
        )
    )

    if df_difference <= 0:
        raise ValueError(
            "Invalid degrees of freedom for likelihood-ratio test."
        )

    lr_statistic = max(lr_statistic, 0)

    p_value = chi2.sf(
        lr_statistic,
        df_difference
    )

    return {
        "comparison": comparison_name,
        "LR_statistic": lr_statistic,
        "degrees_of_freedom": df_difference,
        "p_value": p_value
    }


def coefficient_table(result, model_name):

    params = result.params
    confidence = result.conf_int()

    rows = []

    for term in params.index:

        coefficient = params[term]

        lower = confidence.loc[term, 0]
        upper = confidence.loc[term, 1]

        rows.append({
            "model": model_name,
            "term": term,
            "coefficient": coefficient,
            "standard_error": result.bse[term],
            "odds_ratio": np.exp(coefficient),
            "OR_95CI_lower": np.exp(lower),
            "OR_95CI_upper": np.exp(upper),
            "p_value": result.pvalues[term]
        })

    return rows


def arm_specific_gene_ors(
    result,
    gene,
    model_name,
    treatment_arms
):
    """
    Calculate gene odds ratios per 1 SD increase
    separately for each treatment arm.

    The model uses arm A as the reference category.
    """

    rows = []

    gene_term = f"{gene}_z"

    params = result.params
    covariance = result.cov_params()

    parameter_names = list(params.index)

    covariance_array = covariance.to_numpy()

    for arm in treatment_arms:

        contrast = np.zeros(len(parameter_names))

        if gene_term not in parameter_names:
            raise ValueError(
                f"Gene coefficient not found: {gene_term}"
            )

        # Main gene effect.
        contrast[
            parameter_names.index(gene_term)
        ] = 1.0

        # Add gene-by-treatment interaction for non-reference arms.
        if str(arm) != REFERENCE_ARM:

            interaction_term = (
                f"C(treatment_arm)[T.{arm}]:{gene_term}"
            )

            if interaction_term not in parameter_names:
                raise ValueError(
                    f"Interaction coefficient not found: "
                    f"{interaction_term}"
                )

            contrast[
                parameter_names.index(interaction_term)
            ] = 1.0

        # Calculate log odds ratio.
        log_or = float(
            contrast @ params.to_numpy()
        )

        # Calculate standard error.
        variance = float(
            contrast @ covariance_array @ contrast.T
        )

        standard_error = np.sqrt(
            max(variance, 0)
        )

        lower_log = (
            log_or - 1.96 * standard_error
        )

        upper_log = (
            log_or + 1.96 * standard_error
        )

        if standard_error > 0:

            z_statistic = (
                log_or / standard_error
            )

            p_value = (
                2 * norm.sf(abs(z_statistic))
            )

        else:
            p_value = np.nan

        rows.append({
            "model": model_name,
            "gene": gene,
            "treatment_arm": str(arm),
            "OR_per_SD": np.exp(log_or),
            "OR_95CI_lower": np.exp(lower_log),
            "OR_95CI_upper": np.exp(upper_log),
            "p_value": p_value
        })

    return rows


# ============================================================
# 4. INDIVIDUAL GENE INTERACTION MODELS
# ============================================================

print("\n[3/7] Fitting individual gene interaction models...")

interaction_results = []
coefficient_results = []
arm_or_results = []

single_gene_models = {}

for gene in GENES:

    gene_z = f"{gene}_z"

    print(f"\nAnalysing {gene}...")

    # Reduced model: no interaction.
    reduced_formula = (
        f"RD_binary ~ C(treatment_arm) + {gene_z}"
    )

    # Full model: gene-by-treatment interaction.
    full_formula = (
        f"RD_binary ~ C(treatment_arm) * {gene_z}"
    )

    reduced = fit_logistic(
        reduced_formula,
        df
    )

    full = fit_logistic(
        full_formula,
        df
    )

    single_gene_models[gene] = full

    lrt = likelihood_ratio_test(
        reduced,
        full,
        f"{gene}_by_treatment_interaction"
    )

    lrt["gene"] = gene

    interaction_results.append(lrt)

    coefficient_results.extend(
        coefficient_table(
            full,
            f"{gene}_interaction_model"
        )
    )

    arm_or_results.extend(
        arm_specific_gene_ors(
            full,
            gene,
            f"{gene}_interaction_model",
            arms
        )
    )

    print(
        f"{gene} interaction test: "
        f"LR={lrt['LR_statistic']:.4f}, "
        f"df={lrt['degrees_of_freedom']}, "
        f"p={lrt['p_value']:.6g}"
    )


# ============================================================
# 5. COMBINED CDK4 + LYN INTERACTION MODEL
# ============================================================

print(
    "\n[4/7] Fitting combined CDK4 + LYN interaction model..."
)

reduced_combined_formula = (
    "RD_binary ~ C(treatment_arm) + CDK4_z + LYN_z"
)

full_combined_formula = (
    "RD_binary ~ C(treatment_arm) * (CDK4_z + LYN_z)"
)

reduced_combined = fit_logistic(
    reduced_combined_formula,
    df
)

full_combined = fit_logistic(
    full_combined_formula,
    df
)

combined_lrt = likelihood_ratio_test(
    reduced_combined,
    full_combined,
    "CDK4_LYN_combined_treatment_interaction"
)

combined_lrt["gene"] = "CDK4 + LYN"

interaction_results.append(combined_lrt)

coefficient_results.extend(
    coefficient_table(
        full_combined,
        "CDK4_LYN_combined_interaction_model"
    )
)

for gene in GENES:

    arm_or_results.extend(
        arm_specific_gene_ors(
            full_combined,
            gene,
            "CDK4_LYN_combined_interaction_model",
            arms
        )
    )

print(
    "Combined interaction test: "
    f"LR={combined_lrt['LR_statistic']:.4f}, "
    f"df={combined_lrt['degrees_of_freedom']}, "
    f"p={combined_lrt['p_value']:.6g}"
)


# ============================================================
# 6. MULTIPLE-TESTING CORRECTION
# ============================================================

print("\n[5/7] Applying multiple-testing correction...")

interaction_df = pd.DataFrame(
    interaction_results
)

# Correct the three planned interaction tests together.
interaction_df["FDR_BH"] = multipletests(
    interaction_df["p_value"],
    method="fdr_bh"
)[1]

coefficient_df = pd.DataFrame(
    coefficient_results
)

# Coefficient tests are exploratory and corrected together.
coefficient_df["FDR_BH"] = multipletests(
    coefficient_df["p_value"],
    method="fdr_bh"
)[1]

arm_or_df = pd.DataFrame(
    arm_or_results
)

# Arm-specific associations are a separate exploratory family.
arm_or_df["FDR_BH"] = multipletests(
    arm_or_df["p_value"],
    method="fdr_bh"
)[1]


# ============================================================
# 7. SAVE RESULTS
# ============================================================

print("\n[6/7] Saving results...")

interaction_df.to_csv(
    OUTPUT_DIR / "gene_treatment_interaction_LRT.csv",
    index=False
)

coefficient_df.to_csv(
    OUTPUT_DIR / "gene_treatment_interaction_coefficients.csv",
    index=False
)

arm_or_df.to_csv(
    OUTPUT_DIR / "gene_OR_by_treatment_arm.csv",
    index=False
)

# Save model fit summary.
model_fit_rows = []

for gene in GENES:

    reduced_result = fit_logistic(
        f"RD_binary ~ C(treatment_arm) + {gene}_z",
        df
    )

    full_result = single_gene_models[gene]

    model_fit_rows.extend([
        {
            "model": f"{gene}_reduced",
            "AIC": reduced_result.aic,
            "log_likelihood": reduced_result.llf,
            "number_of_parameters": len(reduced_result.params)
        },
        {
            "model": f"{gene}_full_interaction",
            "AIC": full_result.aic,
            "log_likelihood": full_result.llf,
            "number_of_parameters": len(full_result.params)
        }
    ])

model_fit_rows.extend([
    {
        "model": "CDK4_LYN_reduced",
        "AIC": reduced_combined.aic,
        "log_likelihood": reduced_combined.llf,
        "number_of_parameters": len(reduced_combined.params)
    },
    {
        "model": "CDK4_LYN_full_interaction",
        "AIC": full_combined.aic,
        "log_likelihood": full_combined.llf,
        "number_of_parameters": len(full_combined.params)
    }
])

model_fit_df = pd.DataFrame(model_fit_rows)

model_fit_df.to_csv(
    OUTPUT_DIR / "interaction_model_fit_summary.csv",
    index=False
)


# ============================================================
# 8. CREATE ODDS RATIO PLOT
# ============================================================

print("\n[7/7] Creating interaction plot...")

plot_data = arm_or_df[
    arm_or_df["model"] ==
    "CDK4_LYN_combined_interaction_model"
].copy()

fig, axes = plt.subplots(
    1,
    2,
    figsize=(12, 5)
)

for ax, gene in zip(axes, GENES):

    subset = plot_data[
        plot_data["gene"] == gene
    ].copy()

    x = np.arange(len(subset))

    odds_ratios = subset[
        "OR_per_SD"
    ].to_numpy()

    lower = subset[
        "OR_95CI_lower"
    ].to_numpy()

    upper = subset[
        "OR_95CI_upper"
    ].to_numpy()

    ax.errorbar(
        odds_ratios,
        x,
        xerr=[
            odds_ratios - lower,
            upper - odds_ratios
        ],
        fmt="o",
        capsize=5
    )

    ax.axvline(
        1.0,
        linestyle="--"
    )

    ax.set_yticks(x)

    ax.set_yticklabels(
        subset["treatment_arm"].astype(str)
    )

    ax.set_xlabel(
        "Odds ratio per 1 SD increase"
    )

    ax.set_title(gene)

    ax.invert_yaxis()

fig.suptitle(
    "CDK4 and LYN Associations with Residual Disease by Treatment Arm"
)

plt.tight_layout()

plt.savefig(
    OUTPUT_DIR / "CDK4_LYN_treatment_arm_OR_plot.png",
    dpi=300,
    bbox_inches="tight"
)

plt.close()


# ============================================================
# 9. FINAL REPORT
# ============================================================

print("\n" + "=" * 70)
print("GENE-TREATMENT INTERACTION ANALYSIS COMPLETED")
print("=" * 70)

print("\nINTERACTION LIKELIHOOD-RATIO TESTS")

print(
    interaction_df[
        [
            "gene",
            "LR_statistic",
            "degrees_of_freedom",
            "p_value",
            "FDR_BH"
        ]
    ].round(5).to_string(index=False)
)

print("\nGENE ODDS RATIOS BY TREATMENT ARM")

print(
    arm_or_df[
        arm_or_df["model"] ==
        "CDK4_LYN_combined_interaction_model"
    ][
        [
            "gene",
            "treatment_arm",
            "OR_per_SD",
            "OR_95CI_lower",
            "OR_95CI_upper",
            "p_value",
            "FDR_BH"
        ]
    ].round(4).to_string(index=False)
)

print("\nMODEL FIT SUMMARY")

print(
    model_fit_df.round(4).to_string(index=False)
)

print("\nOUTPUT DIRECTORY:")
print(OUTPUT_DIR)

print("\nGENERATED FILES:")

for file in sorted(OUTPUT_DIR.iterdir()):
    print(" -", file.name)

print("\nINTERPRETATION REMINDERS:")
print("1. RD = 1 and pCR = 0.")
print("2. OR above 1 indicates higher odds of residual disease.")
print("3. OR below 1 indicates lower odds of residual disease.")
print(
    "4. Interaction LRT tests whether gene-response "
    "associations differ across treatment arms."
)
print(
    "5. These analyses establish associations, not "
    "treatment-specific predictive biomarkers."
)
print(
    "6. Arm-specific odds ratios from the combined model "
    "hold the other gene at its cohort mean."
)
print(
    "7. Interaction tests, coefficient tests and arm-specific "
    "tests are separate multiple-testing families."
)

print("\nAnalysis completed successfully.")
