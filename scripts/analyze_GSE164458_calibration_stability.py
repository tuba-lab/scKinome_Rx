
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from scipy.special import logit
from scipy.stats import bootstrap

import statsmodels.api as sm

from sklearn.metrics import (
    roc_auc_score,
    brier_score_loss,
    log_loss,
    roc_curve,
)
from sklearn.calibration import calibration_curve


# =========================================================
# 1. PATHS AND SETTINGS
# =========================================================

ROOT = Path(__file__).resolve().parents[1]

INPUT_FILE = (
    ROOT
    / "results"
    / "GSE164458_Nine_Gene_Analysis"
    / "Clinical_Adjusted_Repeated_CV"
    / "clinical_adjusted_repeat_predictions.csv"
)

OUTPUT_DIR = (
    ROOT
    / "results"
    / "GSE164458_Nine_Gene_Analysis"
    / "Clinical_Adjusted_Calibration_Stability"
)

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

N_BOOTSTRAPS = 2000
RANDOM_STATE = 42

MODEL_ORDER = [
    "M1_Clinical_only",
    "M2_Clinical_plus_CDK4",
    "M3_Clinical_plus_LYN",
    "M4_Clinical_plus_CDK4_LYN",
]

MODEL_LABELS = {
    "M1_Clinical_only": "Clinical only",
    "M2_Clinical_plus_CDK4": "Clinical + CDK4",
    "M3_Clinical_plus_LYN": "Clinical + LYN",
    "M4_Clinical_plus_CDK4_LYN": "Clinical + CDK4 + LYN",
}


# =========================================================
# 2. LOAD REPEATED OUT-OF-FOLD PREDICTIONS
# =========================================================

print("=" * 70)
print("CALIBRATION AND PREDICTION STABILITY ANALYSIS")
print("=" * 70)

df = pd.read_csv(INPUT_FILE)

required = [
    "Repeat",
    "Model",
    "Patient_Index",
    "Actual_RD",
    "Predicted_RD_Probability",
]

missing = [c for c in required if c not in df.columns]

if missing:
    raise ValueError(f"Missing columns: {missing}")

df = df[required].copy()

if not df["Model"].isin(MODEL_ORDER).all():
    raise ValueError("Unexpected model names found.")

if not df["Predicted_RD_Probability"].between(0, 1).all():
    raise ValueError("Predicted probabilities outside [0, 1].")

# Each patient must have exactly one held-out prediction
# per model in every repeat.
counts = (
    df.groupby(["Model", "Repeat", "Patient_Index"])
    .size()
)

if not (counts == 1).all():
    raise ValueError(
        "Duplicate or missing patient predictions detected."
    )

print(f"\nPrediction records: {len(df)}")
print(f"Models: {df['Model'].nunique()}")
print(f"Repeats: {df['Repeat'].nunique()}")
print(f"Patients per model/repeat: {df['Patient_Index'].nunique()}")

# Verify that actual outcomes agree across repeats and models.
outcome_counts = (
    df.groupby("Patient_Index")["Actual_RD"]
    .nunique()
)

if not (outcome_counts == 1).all():
    raise ValueError("Patient outcomes differ across prediction records.")


# =========================================================
# 3. CALIBRATION INTERCEPT AND SLOPE
# =========================================================

def calibration_statistics(y_true, probabilities):

    probabilities = np.clip(
        probabilities,
        1e-6,
        1 - 1e-6,
    )

    prediction_log_odds = logit(probabilities)

    # Calibration-in-the-large:
    # Fix slope at 1 and estimate intercept.
    intercept_model = sm.GLM(
        y_true,
        np.ones((len(y_true), 1)),
        family=sm.families.Binomial(),
        offset=prediction_log_odds,
    ).fit()

    calibration_intercept = intercept_model.params[0]

    # Calibration slope and intercept:
    # Ideal intercept = 0, slope = 1.
    X = sm.add_constant(prediction_log_odds)

    slope_model = sm.GLM(
        y_true,
        X,
        family=sm.families.Binomial(),
    ).fit()

    joint_intercept = slope_model.params[0]
    calibration_slope = slope_model.params[1]

    return (
        calibration_intercept,
        joint_intercept,
        calibration_slope,
    )


# =========================================================
# 4. CALCULATE METRICS FOR EACH REPEAT
# =========================================================

repeat_rows = []

for model_name in MODEL_ORDER:

    model_data = df[df["Model"] == model_name]

    for repeat in sorted(model_data["Repeat"].unique()):

        part = model_data[
            model_data["Repeat"] == repeat
        ].sort_values("Patient_Index")

        y = part["Actual_RD"].to_numpy()
        p = part["Predicted_RD_Probability"].to_numpy()

        cal_intercept, joint_intercept, cal_slope = (
            calibration_statistics(y, p)
        )

        repeat_rows.append({
            "Model": model_name,
            "Repeat": repeat,
            "ROC_AUC": roc_auc_score(y, p),
            "Brier_Score": brier_score_loss(y, p),
            "Log_Loss": log_loss(y, p, labels=[0, 1]),
            "Calibration_Intercept": cal_intercept,
            "Joint_Calibration_Intercept": joint_intercept,
            "Calibration_Slope": cal_slope,
        })

repeat_metrics = pd.DataFrame(repeat_rows)

repeat_metrics.to_csv(
    OUTPUT_DIR / "calibration_metrics_by_repeat.csv",
    index=False,
)


# =========================================================
# 5. SUMMARIZE CALIBRATION ACROSS REPEATS
# =========================================================

calibration_summary = (
    repeat_metrics
    .groupby("Model")
    .agg({
        "ROC_AUC": ["mean", "std"],
        "Brier_Score": ["mean", "std"],
        "Log_Loss": ["mean", "std"],
        "Calibration_Intercept": ["mean", "std"],
        "Calibration_Slope": ["mean", "std"],
    })
)

calibration_summary.columns = [
    f"{metric}_{stat}"
    for metric, stat in calibration_summary.columns
]

calibration_summary = calibration_summary.reset_index()

calibration_summary.to_csv(
    OUTPUT_DIR / "calibration_summary.csv",
    index=False,
)


# =========================================================
# 6. AVERAGE EACH PATIENT'S 10 OOF PREDICTIONS
# =========================================================

patient_predictions = (
    df.groupby(["Model", "Patient_Index"])
    .agg(
        Actual_RD=("Actual_RD", "first"),
        Mean_Predicted_RD=("Predicted_RD_Probability", "mean"),
        SD_Predicted_RD=("Predicted_RD_Probability", "std"),
        Min_Predicted_RD=("Predicted_RD_Probability", "min"),
        Max_Predicted_RD=("Predicted_RD_Probability", "max"),
    )
    .reset_index()
)

patient_predictions["SD_Predicted_RD"] = (
    patient_predictions["SD_Predicted_RD"].fillna(0)
)

patient_predictions["Prediction_Range"] = (
    patient_predictions["Max_Predicted_RD"]
    - patient_predictions["Min_Predicted_RD"]
)

patient_predictions["Predicted_Class"] = (
    patient_predictions["Mean_Predicted_RD"] >= 0.5
).astype(int)

patient_predictions.to_csv(
    OUTPUT_DIR / "patient_level_prediction_stability.csv",
    index=False,
)


# =========================================================
# 7. PATIENT-LEVEL PERFORMANCE ON MEAN OOF PREDICTIONS
# =========================================================

aggregate_rows = []

for model_name in MODEL_ORDER:

    part = patient_predictions[
        patient_predictions["Model"] == model_name
    ].sort_values("Patient_Index")

    y = part["Actual_RD"].to_numpy()
    p = part["Mean_Predicted_RD"].to_numpy()

    cal_intercept, joint_intercept, cal_slope = (
        calibration_statistics(y, p)
    )

    aggregate_rows.append({
        "Model": model_name,
        "N_Patients": len(part),
        "ROC_AUC": roc_auc_score(y, p),
        "Brier_Score": brier_score_loss(y, p),
        "Log_Loss": log_loss(y, p, labels=[0, 1]),
        "Calibration_Intercept": cal_intercept,
        "Joint_Calibration_Intercept": joint_intercept,
        "Calibration_Slope": cal_slope,
        "Mean_Prediction_SD": part["SD_Predicted_RD"].mean(),
        "Median_Prediction_SD": part["SD_Predicted_RD"].median(),
        "Mean_Prediction_Range": part["Prediction_Range"].mean(),
    })

aggregate_metrics = pd.DataFrame(aggregate_rows)

aggregate_metrics.to_csv(
    OUTPUT_DIR / "mean_OOF_patient_level_metrics.csv",
    index=False,
)


# =========================================================
# 8. PATIENT-LEVEL BOOTSTRAP CONFIDENCE INTERVALS
# =========================================================

rng = np.random.default_rng(RANDOM_STATE)

bootstrap_rows = []

for model_name in MODEL_ORDER:

    part = patient_predictions[
        patient_predictions["Model"] == model_name
    ].sort_values("Patient_Index")

    y = part["Actual_RD"].to_numpy()
    p = part["Mean_Predicted_RD"].to_numpy()

    auc_values = []
    brier_values = []

    for _ in range(N_BOOTSTRAPS):

        indices = rng.integers(
            0,
            len(y),
            size=len(y),
        )

        y_boot = y[indices]
        p_boot = p[indices]

        # AUC requires both outcome classes in the bootstrap sample.
        if len(np.unique(y_boot)) < 2:
            continue

        auc_values.append(
            roc_auc_score(y_boot, p_boot)
        )

        brier_values.append(
            brier_score_loss(y_boot, p_boot)
        )

    auc_ci = np.percentile(
        auc_values, [2.5, 97.5]
    )

    brier_ci = np.percentile(
        brier_values, [2.5, 97.5]
    )

    bootstrap_rows.append({
        "Model": model_name,
        "Bootstrap_Replicates": len(auc_values),
        "ROC_AUC": roc_auc_score(y, p),
        "ROC_AUC_CI_Lower": auc_ci[0],
        "ROC_AUC_CI_Upper": auc_ci[1],
        "Brier_Score": brier_score_loss(y, p),
        "Brier_CI_Lower": brier_ci[0],
        "Brier_CI_Upper": brier_ci[1],
    })

bootstrap_results = pd.DataFrame(bootstrap_rows)

bootstrap_results.to_csv(
    OUTPUT_DIR / "patient_level_bootstrap_intervals.csv",
    index=False,
)


# =========================================================
# 9. CALIBRATION CURVE
# =========================================================

plt.figure(figsize=(8, 7))

for model_name in MODEL_ORDER:

    part = patient_predictions[
        patient_predictions["Model"] == model_name
    ]

    y = part["Actual_RD"].to_numpy()
    p = part["Mean_Predicted_RD"].to_numpy()

    observed, predicted = calibration_curve(
        y,
        p,
        n_bins=10,
        strategy="quantile",
    )

    plt.plot(
        predicted,
        observed,
        marker="o",
        linewidth=2,
        label=MODEL_LABELS[model_name],
    )

plt.plot(
    [0, 1],
    [0, 1],
    linestyle="--",
    label="Perfect calibration",
)

plt.xlabel("Mean predicted probability of residual disease")
plt.ylabel("Observed proportion of residual disease")
plt.title("Calibration curves: clinically adjusted models")
plt.legend()
plt.grid(alpha=0.25)
plt.tight_layout()

plt.savefig(
    OUTPUT_DIR / "clinical_adjusted_calibration_curves.png",
    dpi=300,
)

plt.close()


# =========================================================
# 10. ROC CURVES FROM MEAN OOF PREDICTIONS
# =========================================================

plt.figure(figsize=(8, 7))

for model_name in MODEL_ORDER:

    part = patient_predictions[
        patient_predictions["Model"] == model_name
    ]

    y = part["Actual_RD"].to_numpy()
    p = part["Mean_Predicted_RD"].to_numpy()

    fpr, tpr, _ = roc_curve(y, p)
    auc = roc_auc_score(y, p)

    plt.plot(
        fpr,
        tpr,
        linewidth=2,
        label=f"{MODEL_LABELS[model_name]} (AUC={auc:.3f})",
    )

plt.plot(
    [0, 1],
    [0, 1],
    linestyle="--",
    label="Random classifier",
)

plt.xlabel("False positive rate")
plt.ylabel("True positive rate")
plt.title("ROC curves: averaged repeated out-of-fold predictions")
plt.legend()
plt.grid(alpha=0.25)
plt.tight_layout()

plt.savefig(
    OUTPUT_DIR / "clinical_adjusted_ROC_curves.png",
    dpi=300,
)

plt.close()


# =========================================================
# 11. PREDICTION STABILITY PLOT
# =========================================================

plt.figure(figsize=(9, 6))

stability_data = [
    patient_predictions.loc[
        patient_predictions["Model"] == model_name,
        "SD_Predicted_RD",
    ].to_numpy()
    for model_name in MODEL_ORDER
]

plt.boxplot(
    stability_data,
    tick_labels=[
        MODEL_LABELS[m]
        for m in MODEL_ORDER
    ],
)

plt.ylabel("Standard deviation of predicted risk across repeats")
plt.title("Patient-level prediction stability")
plt.xticks(rotation=15, ha="right")
plt.grid(axis="y", alpha=0.25)
plt.tight_layout()

plt.savefig(
    OUTPUT_DIR / "patient_prediction_stability.png",
    dpi=300,
)

plt.close()


# =========================================================
# 12. PRINT RESULTS
# =========================================================

print("\n" + "=" * 70)
print("CALIBRATION SUMMARY ACROSS REPEATS")
print("=" * 70)

print(calibration_summary.round(4).to_string(index=False))

print("\n" + "=" * 70)
print("MEAN OOF PATIENT-LEVEL METRICS")
print("=" * 70)

print(aggregate_metrics.round(4).to_string(index=False))

print("\n" + "=" * 70)
print("PATIENT-LEVEL BOOTSTRAP INTERVALS")
print("=" * 70)

print(bootstrap_results.round(4).to_string(index=False))

print("\n" + "=" * 70)
print("ANALYSIS COMPLETED")
print("=" * 70)

print(f"\nResults saved in:\n{OUTPUT_DIR}")

print(
    "\nInterpretation note: bootstrap intervals use averaged "
    "out-of-fold predictions and do not include model-refitting "
    "or cross-validation uncertainty."
)
