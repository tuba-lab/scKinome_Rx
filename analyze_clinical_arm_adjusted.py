
import pandas as pd
import numpy as np
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests
from pathlib import Path

df = pd.read_csv(
    "results/GSE164458_candidate_expression_with_metadata.csv"
)

genes = [
    "CDK4", "CDK6", "ABL2", "AKT2", "AKT3",
    "PIK3CA", "PIK3R3", "MTOR", "MAPK6", "MAPK7",
    "MAPK13", "MAPK15", "CDK9", "CDK12",
    "CDK16", "CDK18", "CDK19"
]

# RD = 1; pCR = 0
df["RD_outcome"] = (
    df["pathologic_complete_response"] == "RD"
).astype(int)

results = []

for gene in genes:
    data = df[
        [gene, "RD_outcome", "planned_arm_code"]
    ].dropna().copy()

    try:
        model = smf.logit(
            f"RD_outcome ~ Q('{gene}') + C(planned_arm_code)",
            data=data
        ).fit(disp=False, cov_type="HC3")

        term = f"Q('{gene}')"
        beta = model.params[term]
        ci_low, ci_high = model.conf_int().loc[term]

        results.append({
            "gene": gene,
            "n_patients": len(data),
            "odds_ratio_per_expression_unit": np.exp(beta),
            "OR_CI_lower": np.exp(ci_low),
            "OR_CI_upper": np.exp(ci_high),
            "p_value": model.pvalues[term]
        })

    except Exception as error:
        print(f"Could not fit {gene}: {error}")

result = pd.DataFrame(results)

result["adjusted_p_value"] = multipletests(
    result["p_value"], method="fdr_bh"
)[1]

result = result.sort_values("adjusted_p_value")

Path("results").mkdir(exist_ok=True)
result.to_csv(
    "results/GSE164458_arm_adjusted_gene_models.csv",
    index=False
)

print("\nArm-adjusted clinical analysis")
print("Outcome: RD=1, pCR=0")
print("Adjustment: treatment arm")
print("\nResults:")
print(result.to_string(index=False))
print("\nSaved: results/GSE164458_arm_adjusted_gene_models.csv")
