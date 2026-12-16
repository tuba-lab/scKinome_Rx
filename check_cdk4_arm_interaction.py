
import pandas as pd
import numpy as np
import statsmodels.formula.api as smf
from scipy.stats import chi2

# Load the existing clinical dataset
df = pd.read_csv(
    "results/GSE164458_candidate_expression_with_metadata.csv"
)

# Define outcome: RD = 1, pCR = 0
df["RD_outcome"] = (
    df["pathologic_complete_response"] == "RD"
).astype(int)

# Keep the intended variables and remove incomplete records
df = df[
    ["CDK4", "RD_outcome", "planned_arm_code"]
].dropna().copy()

# Standardize CDK4 expression
df["CDK4_z"] = (
    df["CDK4"] - df["CDK4"].mean()
) / df["CDK4"].std(ddof=1)

print("Patients:", len(df))
print("\nTreatment-arm counts:")
print(df["planned_arm_code"].value_counts().sort_index())

# Model 1: common CDK4 association across arms
model_main = smf.logit(
    "RD_outcome ~ CDK4_z + C(planned_arm_code)",
    data=df
).fit(disp=False)

# Model 2: allow the CDK4 association to differ by arm
model_interaction = smf.logit(
    "RD_outcome ~ CDK4_z * C(planned_arm_code)",
    data=df
).fit(disp=False)

# Joint likelihood-ratio test for the interaction terms
lr_stat = 2 * (
    model_interaction.llf - model_main.llf
)
df_difference = (
    model_interaction.df_model - model_main.df_model
)
interaction_p = chi2.sf(lr_stat, df_difference)

print("\nModel 1: CDK4 + treatment arm")
print("CDK4 OR per 1 SD:", round(np.exp(model_main.params["CDK4_z"]), 4))
print("CDK4 coefficient p-value:", model_main.pvalues["CDK4_z"])

print("\nModel 2: CDK4 * treatment arm")
print("Interaction likelihood-ratio statistic:", round(lr_stat, 4))
print("Degrees of freedom:", int(df_difference))
print("Joint interaction p-value:", interaction_p)

# Estimate CDK4 OR separately for each arm
print("\nCDK4 association within each arm:")

for arm in sorted(df["planned_arm_code"].unique()):
    term = f"CDK4_z:C(planned_arm_code)[T.{arm}]"

    if arm == sorted(df["planned_arm_code"].unique())[0]:
        beta = model_interaction.params["CDK4_z"]
    else:
        beta = (
            model_interaction.params["CDK4_z"]
            + model_interaction.params.get(term, 0)
        )

    print(f"Arm {arm}: OR per 1 SD = {np.exp(beta):.4f}")

print("\nInterpretation:")
if interaction_p < 0.05:
    print(
        "Evidence suggests the CDK4 association differs across "
        "at least some treatment arms. Examine arm-specific "
        "estimates and confidence intervals."
    )
else:
    print(
        "No statistically significant evidence that the CDK4 "
        "association differs across treatment arms."
    )

print(
    "\nThis is an exploratory interaction analysis, not proof "
    "of a drug-specific predictive biomarker."
)
