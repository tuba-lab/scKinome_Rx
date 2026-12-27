
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from scipy import stats


# ============================================================
# 1. PATHS AND SETTINGS
# ============================================================

BASE_DIR = Path(__file__).resolve().parent.parent

INPUT_FILE = (
    BASE_DIR
    / "results"
    / "GSE164458_Nine_Gene_Analysis"
    / "Repeated_CV"
    / "repeated_cv_repeat_metrics.csv"
)

OUTPUT_DIR = (
    BASE_DIR
    / "results"
    / "GSE164458_Nine_Gene_Analysis"
    / "Repeated_CV"
)

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

REFERENCE_MODEL = "Model_4_Arm_plus_CDK4_LYN"

COMPARISON_MODELS = [
    "Model_1_Treatment_Arm",
    "Model_2_Arm_plus_CDK4",
    "Model_3_Arm_plus_LYN",
    "Model_5_Arm_plus_All_Nine_Genes"
]

METRICS = [
    "ROC_AUC",
    "Brier_Score",
    "Log_Loss"
]

print("=" * 70)
print("PAIRED REPEATED CROSS-VALIDATION MODEL COMPARISON")
print("=" * 70)


# ============================================================
# 2. LOAD RESULTS
# ============================================================

print("\n[1/5] Loading repeated CV results...")

if not INPUT_FILE.exists():
    raise FileNotFoundError(
        f"Input file not found: {INPUT_FILE}"
    )

df = pd.read_csv(INPUT_FILE)

required_columns = [
    "model",
    "repeat"
] + METRICS

missing = [
    col for col in required_columns
    if col not in df.columns
]

if missing:
    raise ValueError(
        f"Missing columns: {missing}"
    )

print("\nAvailable models:")
print(df["model"].unique())

print("\nNumber of repeats:")
print(df["repeat"].nunique())


# ============================================================
# 3. VALIDATE REPEATED RESULTS
# ============================================================

print("\n[2/5] Validating repeated CV results...")

expected_models = [
    REFERENCE_MODEL
] + COMPARISON_MODELS

for model in expected_models:

    if model not in df["model"].unique():
        raise ValueError(
            f"Model missing from results: {model}"
        )

repeat_counts = (
    df.groupby("model")["repeat"]
    .nunique()
)

if not (repeat_counts == repeat_counts.iloc[0]).all():
    raise ValueError(
        "Models do not have equal numbers of repeats."
    )

if df.duplicated(["model", "repeat"]).any():
    raise ValueError(
        "Duplicate model-repeat records found."
    )

# Pivot results so the same repeat is aligned across models.
wide = {}

for metric in METRICS:

    wide[metric] = df.pivot(
        index="repeat",
        columns="model",
        values=metric
    )

    if wide[metric].isna().any().any():
        raise ValueError(
            f"Missing values found in {metric}."
        )

print(
    f"Validated {len(repeat_counts)} repeats "
    f"for all five models."
)


# ============================================================
# 4. PAIRED MODEL COMPARISON
# ============================================================

print("\n[3/5] Performing paired model comparisons...")

comparison_results = []

for comparison_model in COMPARISON_MODELS:

    for metric in METRICS:

        reference_values = wide[metric][
            REFERENCE_MODEL
        ]

        comparison_values = wide[metric][
            comparison_model
        ]

        # Positive difference means reference is better
        # for all three metrics:
        # AUC: higher is better
        # Brier and Log Loss: lower is better

        if metric == "ROC_AUC":

            differences = (
                reference_values - comparison_values
            )

        else:

            differences = (
                comparison_values - reference_values
            )

        n = len(differences)

        mean_difference = differences.mean()

        sd_difference = differences.std(ddof=1)

        median_difference = differences.median()

        wins = int((differences > 0).sum())

        ties = int((differences == 0).sum())

        losses = int((differences < 0).sum())

        # Descriptive t-based interval.
        # Repeated CV differences are correlated across repeats,
        # so this interval is not a definitive inferential CI.

        if n > 1:

            standard_error = (
                sd_difference / np.sqrt(n)
            )

            critical_value = stats.t.ppf(
                0.975,
                df=n - 1
            )

            ci_lower = (
                mean_difference
                - critical_value * standard_error
            )

            ci_upper = (
                mean_difference
                + critical_value * standard_error
            )

        else:

            ci_lower = np.nan
            ci_upper = np.nan

        comparison_results.append({

            "reference_model": REFERENCE_MODEL,

            "comparison_model": comparison_model,

            "metric": metric,

            "reference_mean": reference_values.mean(),

            "comparison_mean": comparison_values.mean(),

            "mean_difference_reference_better": mean_difference,

            "median_difference": median_difference,

            "difference_SD": sd_difference,

            "descriptive_95CI_lower": ci_lower,

            "descriptive_95CI_upper": ci_upper,

            "reference_better_repeats": wins,

            "ties": ties,

            "comparison_better_repeats": losses,

            "number_of_repeats": n

        })

comparison_df = pd.DataFrame(
    comparison_results
)


# ============================================================
# 5. CREATE REPEAT-WISE DIFFERENCE TABLE
# ============================================================

print("\n[4/5] Creating repeat-wise comparison table...")

repeat_comparisons = []

for comparison_model in COMPARISON_MODELS:

    for repeat_number in wide["ROC_AUC"].index:

        row = {
            "repeat": repeat_number,
            "reference_model": REFERENCE_MODEL,
            "comparison_model": comparison_model
        }

        for metric in METRICS:

            reference_value = wide[metric].loc[
                repeat_number,
                REFERENCE_MODEL
            ]

            comparison_value = wide[metric].loc[
                repeat_number,
                comparison_model
            ]

            if metric == "ROC_AUC":

                difference = (
                    reference_value - comparison_value
                )

            else:

                difference = (
                    comparison_value - reference_value
                )

            row[f"{metric}_reference_better_difference"] = (
                difference
            )

        repeat_comparisons.append(row)

repeat_comparison_df = pd.DataFrame(
    repeat_comparisons
)


# ============================================================
# 6. SAVE CSV RESULTS
# ============================================================

comparison_file = (
    OUTPUT_DIR
    / "paired_repeated_CV_comparison.csv"
)

repeat_file = (
    OUTPUT_DIR
    / "paired_repeated_CV_repeat_differences.csv"
)

comparison_df.to_csv(
    comparison_file,
    index=False
)

repeat_comparison_df.to_csv(
    repeat_file,
    index=False
)


# ============================================================
# 7. CREATE AUC DIFFERENCE PLOT
# ============================================================

print("\n[5/5] Creating comparison visualization...")

auc_results = comparison_df[
    comparison_df["metric"] == "ROC_AUC"
].copy()

# Positive values indicate better AUC for Model 4.
labels = [
    name.replace("Model_", "")
    for name in auc_results["comparison_model"]
]

differences = auc_results[
    "mean_difference_reference_better"
].to_numpy()

lower = auc_results[
    "descriptive_95CI_lower"
].to_numpy()

upper = auc_results[
    "descriptive_95CI_upper"
].to_numpy()

y_positions = np.arange(len(labels))

fig, ax = plt.subplots(figsize=(10, 6))

ax.errorbar(
    differences,
    y_positions,
    xerr=[
        differences - lower,
        upper - differences
    ],
    fmt="o",
    capsize=5
)

ax.axvline(
    x=0,
    linestyle="--"
)

ax.set_yticks(y_positions)
ax.set_yticklabels(labels)

ax.set_xlabel(
    "ROC-AUC Difference (Model 4 minus Comparison Model)"
)

ax.set_title(
    "Paired Repeated CV: CDK4 + LYN Model Comparison"
)

ax.invert_yaxis()

plt.tight_layout()

plot_file = (
    OUTPUT_DIR
    / "paired_repeated_CV_AUC_differences.png"
)

plt.savefig(
    plot_file,
    dpi=300,
    bbox_inches="tight"
)

plt.close()


# ============================================================
# 8. PRINT SUMMARY
# ============================================================

print("\n" + "=" * 70)
print("PAIRED MODEL COMPARISON COMPLETED")
print("=" * 70)

print("\nREFERENCE MODEL:")
print(REFERENCE_MODEL)

print("\nROC-AUC COMPARISONS")
print(
    auc_results[
        [
            "comparison_model",
            "reference_mean",
            "comparison_mean",
            "mean_difference_reference_better",
            "reference_better_repeats",
            "comparison_better_repeats"
        ]
    ].round(4).to_string(index=False)
)

print("\nALL METRIC COMPARISONS")
print(
    comparison_df.round(5).to_string(index=False)
)

print("\nOUTPUT FILES:")

print(comparison_file)
print(repeat_file)
print(plot_file)

print("\nImportant interpretation:")
print(
    "The descriptive intervals are based on repeat-wise "
    "differences. Repeated CV runs overlap in training data "
    "and are not independent experiments. Do not interpret "
    "these intervals as definitive inferential confidence intervals."
)

print("\nAnalysis completed successfully.")
