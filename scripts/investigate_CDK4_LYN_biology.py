
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

from scipy.stats import mannwhitneyu, spearmanr
from statsmodels.stats.multitest import multipletests


# =========================================================
# 1. PATHS AND SETTINGS
# =========================================================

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
    / "CDK4_LYN_Biological_Investigation"
)

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

sns.set_theme(style="whitegrid")

# FIXED: Response category is PCR, not pCR.
COLORS = {
    "RD": "#D95F59",
    "PCR": "#3985B9",
}


# =========================================================
# 2. LOAD AND PREPARE DATA
# =========================================================

print("=" * 70)
print("CDK4-LYN BIOLOGICAL INVESTIGATION")
print("=" * 70)

df = pd.read_csv(INPUT_FILE)

df = df.rename(columns={
    "pathologic_complete_response": "response",
    "planned_arm_code": "treatment_arm",
})

required = [
    "CDK4",
    "LYN",
    "response",
    "treatment_arm",
]

missing = [c for c in required if c not in df.columns]

if missing:
    raise ValueError(f"Missing columns: {missing}")

df = df[required].copy()

df["response"] = (
    df["response"]
    .astype(str)
    .str.strip()
    .str.upper()
)

df["treatment_arm"] = (
    df["treatment_arm"]
    .astype(str)
    .str.strip()
)

df["RD_binary"] = df["response"].map({
    "RD": 1,
    "PCR": 0,
})

for gene in ["CDK4", "LYN"]:
    df[gene] = pd.to_numeric(df[gene], errors="coerce")

if df.isna().any().any():
    print("\nMissing values:")
    print(df.isna().sum())
    raise ValueError(
        "Missing or invalid values found. Inspect the input data."
    )

if not set(df["response"].unique()).issubset({"RD", "PCR"}):
    raise ValueError("Unexpected response categories.")

print(f"\nPatients: {len(df)}")

print("\nResponse distribution:")
print(df["response"].value_counts())

print("\nTreatment arm distribution:")
print(df["treatment_arm"].value_counts())


# =========================================================
# 3. EXPRESSION SUMMARY BY RESPONSE
# =========================================================

summary = (
    df.groupby("response")[["CDK4", "LYN"]]
    .agg(["count", "mean", "std", "median"])
)

summary.to_csv(
    OUTPUT_DIR / "gene_expression_by_response.csv"
)

print("\n" + "=" * 70)
print("GENE EXPRESSION BY RESPONSE")
print("=" * 70)

print(summary.round(4).to_string())


# =========================================================
# 4. MANN-WHITNEY TESTS: RD VS PCR
# =========================================================

comparison_rows = []

for gene in ["CDK4", "LYN"]:

    rd = df.loc[df["response"] == "RD", gene]
    pcr = df.loc[df["response"] == "PCR", gene]

    statistic, p_value = mannwhitneyu(
        rd,
        pcr,
        alternative="two-sided",
    )

    comparison_rows.append({
        "Gene": gene,
        "RD_N": len(rd),
        "PCR_N": len(pcr),
        "RD_Mean": rd.mean(),
        "PCR_Mean": pcr.mean(),
        "RD_Median": rd.median(),
        "PCR_Median": pcr.median(),
        "Mean_Difference_RD_minus_PCR": rd.mean() - pcr.mean(),
        "Mann_Whitney_U": statistic,
        "P_value": p_value,
    })

response_tests = pd.DataFrame(comparison_rows)

response_tests["FDR"] = multipletests(
    response_tests["P_value"],
    method="fdr_bh",
)[1]

response_tests.to_csv(
    OUTPUT_DIR / "gene_response_group_tests.csv",
    index=False,
)

print("\n" + "=" * 70)
print("RESPONSE GROUP COMPARISON")
print("=" * 70)

print(response_tests.round(6).to_string(index=False))


# =========================================================
# 5. EXPRESSION BY RESPONSE AND TREATMENT ARM
# =========================================================

arm_summary = (
    df.groupby(["treatment_arm", "response"])[["CDK4", "LYN"]]
    .agg(["count", "mean", "std", "median"])
)

arm_summary.to_csv(
    OUTPUT_DIR / "gene_expression_by_arm_and_response.csv"
)

print("\n" + "=" * 70)
print("EXPRESSION BY TREATMENT ARM AND RESPONSE")
print("=" * 70)

print(arm_summary.round(4).to_string())


# =========================================================
# 6. RESPONSE COMPARISONS WITHIN EACH TREATMENT ARM
# =========================================================

arm_test_rows = []

for arm in sorted(df["treatment_arm"].unique()):

    subset = df[df["treatment_arm"] == arm]

    for gene in ["CDK4", "LYN"]:

        rd = subset.loc[subset["response"] == "RD", gene]
        pcr = subset.loc[subset["response"] == "PCR", gene]

        if len(rd) == 0 or len(pcr) == 0:
            continue

        statistic, p_value = mannwhitneyu(
            rd,
            pcr,
            alternative="two-sided",
        )

        arm_test_rows.append({
            "Treatment_Arm": arm,
            "Gene": gene,
            "RD_N": len(rd),
            "PCR_N": len(pcr),
            "RD_Mean": rd.mean(),
            "PCR_Mean": pcr.mean(),
            "RD_Median": rd.median(),
            "PCR_Median": pcr.median(),
            "Mean_Difference_RD_minus_PCR": (
                rd.mean() - pcr.mean()
            ),
            "P_value": p_value,
        })

arm_tests = pd.DataFrame(arm_test_rows)

if not arm_tests.empty:

    arm_tests["FDR"] = multipletests(
        arm_tests["P_value"],
        method="fdr_bh",
    )[1]

arm_tests.to_csv(
    OUTPUT_DIR / "gene_response_tests_within_arms.csv",
    index=False,
)

print("\n" + "=" * 70)
print("RESPONSE TESTS WITHIN EACH TREATMENT ARM")
print("=" * 70)

print(arm_tests.round(6).to_string(index=False))


# =========================================================
# 7. SPEARMAN CORRELATION: CDK4 AND LYN
# =========================================================

correlation_groups = {
    "All patients": df,
    "Residual disease": df[df["response"] == "RD"],
    "Complete response": df[df["response"] == "PCR"],
}

for arm in sorted(df["treatment_arm"].unique()):

    correlation_groups[f"Treatment arm {arm}"] = (
        df[df["treatment_arm"] == arm]
    )

correlation_rows = []

for group_name, subset in correlation_groups.items():

    rho, p_value = spearmanr(
        subset["CDK4"],
        subset["LYN"],
    )

    correlation_rows.append({
        "Group": group_name,
        "N": len(subset),
        "Spearman_Rho": rho,
        "P_value": p_value,
    })

correlations = pd.DataFrame(correlation_rows)

correlations["FDR"] = multipletests(
    correlations["P_value"],
    method="fdr_bh",
)[1]

correlations.to_csv(
    OUTPUT_DIR / "CDK4_LYN_spearman_correlations.csv",
    index=False,
)

print("\n" + "=" * 70)
print("CDK4-LYN SPEARMAN CORRELATIONS")
print("=" * 70)

print(correlations.round(6).to_string(index=False))


# =========================================================
# 8. PLOT 1: EXPRESSION BY RESPONSE
# =========================================================

fig, axes = plt.subplots(1, 2, figsize=(12, 5))

for ax, gene in zip(axes, ["CDK4", "LYN"]):

    sns.boxplot(
        data=df,
        x="response",
        y=gene,
        order=["RD", "PCR"],
        hue="response",
        hue_order=["RD", "PCR"],
        palette=COLORS,
        legend=False,
        showfliers=False,
        ax=ax,
    )

    sns.stripplot(
        data=df,
        x="response",
        y=gene,
        order=["RD", "PCR"],
        color="black",
        alpha=0.20,
        size=2,
        ax=ax,
    )

    ax.set_title(f"{gene} expression by response")
    ax.set_xlabel("Treatment response")
    ax.set_ylabel("Expression (processed log2 values)")

plt.tight_layout()

plt.savefig(
    OUTPUT_DIR / "expression_by_response.png",
    dpi=300,
)

plt.close()


# =========================================================
# 9. PLOT 2: EXPRESSION BY RESPONSE WITHIN EACH ARM
# =========================================================

fig, axes = plt.subplots(1, 2, figsize=(13, 5))

for ax, gene in zip(axes, ["CDK4", "LYN"]):

    sns.boxplot(
        data=df,
        x="treatment_arm",
        y=gene,
        hue="response",
        order=sorted(df["treatment_arm"].unique()),
        hue_order=["RD", "PCR"],
        palette=COLORS,
        showfliers=False,
        ax=ax,
    )

    ax.set_title(
        f"{gene}: response groups within treatment arms"
    )

    ax.set_xlabel("Treatment arm")
    ax.set_ylabel("Expression (processed log2 values)")

    ax.legend(title="Response")

plt.tight_layout()

plt.savefig(
    OUTPUT_DIR / "expression_by_arm_and_response.png",
    dpi=300,
)

plt.close()


# =========================================================
# 10. PLOT 3: CDK4-LYN CORRELATION BY RESPONSE
# =========================================================

fig, axes = plt.subplots(1, 2, figsize=(12, 5))

for ax, response in zip(axes, ["RD", "PCR"]):

    subset = df[df["response"] == response]

    sns.regplot(
        data=subset,
        x="CDK4",
        y="LYN",
        scatter_kws={
            "alpha": 0.45,
            "s": 25,
        },
        line_kws={
            "linewidth": 2,
        },
        ax=ax,
    )

    rho, p_value = spearmanr(
        subset["CDK4"],
        subset["LYN"],
    )

    ax.set_title(
        f"{response}: Spearman rho={rho:.3f}, "
        f"p={p_value:.3g}"
    )

    ax.set_xlabel("CDK4 expression")
    ax.set_ylabel("LYN expression")

plt.tight_layout()

plt.savefig(
    OUTPUT_DIR / "CDK4_LYN_correlation_by_response.png",
    dpi=300,
)

plt.close()


# =========================================================
# 11. PLOT 4: CDK4-LYN CORRELATION BY ARM AND RESPONSE
# =========================================================

g = sns.lmplot(
    data=df,
    x="CDK4",
    y="LYN",
    hue="treatment_arm",
    col="response",
    col_order=["RD", "PCR"],
    height=4.5,
    aspect=1,
    scatter_kws={
        "alpha": 0.45,
        "s": 20,
    },
    line_kws={
        "linewidth": 2,
    },
    ci=None,
)

g.set_axis_labels(
    "CDK4 expression",
    "LYN expression",
)

g.set_titles("{col_name}")

g.fig.suptitle(
    "CDK4-LYN relationship by response and treatment arm",
    y=1.04,
)

g.savefig(
    OUTPUT_DIR
    / "CDK4_LYN_relationship_by_arm_and_response.png",
    dpi=300,
)

plt.close(g.fig)


# =========================================================
# 12. FINAL SUMMARY
# =========================================================

print("\n" + "=" * 70)
print("BIOLOGICAL INVESTIGATION COMPLETED")
print("=" * 70)

print(f"\nResults saved in:\n{OUTPUT_DIR}")

print("\nGenerated files:")

for file in sorted(OUTPUT_DIR.iterdir()):
    print(file.name)

print("\nInterpretation caution:")
print(
    "Subgroup comparisons are exploratory. A significant result "
    "in one treatment arm and a non-significant result in another "
    "does not establish a treatment-specific effect."
)

print(
    "Formal interaction tests are needed for that conclusion."
)
