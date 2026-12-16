
import pandas as pd
import numpy as np
import statsmodels.formula.api as smf

df = pd.read_csv(
    "results/GSE164458_candidate_expression_with_metadata.csv"
)

df["RD_outcome"] = (
    df["pathologic_complete_response"] == "RD"
).astype(int)

# Standardize CDK4 using the cohort's observed mean and SD.
df["CDK4_z"] = (
    df["CDK4"] - df["CDK4"].mean()
) / df["CDK4"].std(ddof=1)

model = smf.logit(
    "RD_outcome ~ CDK4_z + C(planned_arm_code)",
    data=df
).fit(disp=False, cov_type="HC3")

beta = model.params["CDK4_z"]
ci_low, ci_high = model.conf_int().loc["CDK4_z"]

print("CDK4 clinical robustness check")
print("Patients:", len(df))
print("Outcome: RD=1, pCR=0")
print("Adjusted for treatment arm")
print("OR per 1 SD increase:", round(np.exp(beta), 4))
print(
    "95% CI:",
    (round(np.exp(ci_low), 4), round(np.exp(ci_high), 4))
)
print("P-value:", model.pvalues["CDK4_z"])
