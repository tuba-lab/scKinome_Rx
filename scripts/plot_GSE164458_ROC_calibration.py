
from pathlib import Path

import pandas as pd
import matplotlib.pyplot as plt

from sklearn.metrics import (
    roc_curve,
    roc_auc_score,
    brier_score_loss,
    log_loss
)
from sklearn.calibration import calibration_curve


# --------------------------------------------------
# 1. PATHS AND SETTINGS
# --------------------------------------------------

BASE_DIR = Path(__file__).resolve().parents[1]

INPUT_FILE = (
    BASE_DIR
    / "results"
    / "GSE164458_Nine_Gene_Analysis"
    / "clinical_prediction_oof_predictions.csv"
)

OUTPUT_DIR = (
    BASE_DIR
    / "results"
    / "GSE164458_Nine_Gene_Analysis"
)

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

MODEL_COLUMNS = {
    "Treatment arm only": "Model_1_Treatment_Arm",
    "Arm + CDK4": "Model_2_Arm_plus_CDK4",
    "Arm + LYN": "Model_3_Arm_plus_LYN",
    "Arm + CDK4 + LYN": "Model_4_Arm_plus_CDK4_LYN",
    "Arm + all nine genes": "Model_5_Arm_plus_All_Nine_Genes",
}


# --------------------------------------------------
# 2. LOAD AND CHECK DATA
# --------------------------------------------------

print("Loading out-of-fold predictions...")

df = pd.read_csv(INPUT_FILE)

required_columns = ["response", "RD_binary"] + list(
    MODEL_COLUMNS.values()
)

missing = [col for col in required_columns if col not in df.columns]

if missing:
    raise ValueError(f"Missing required columns: {missing}")

df = df.dropna(subset=required_columns).copy()

y_true = df["RD_binary"].astype(int).to_numpy()

if set(y_true) != {0, 1}:
    raise ValueError("RD_binary must contain both 0 and 1.")

print(f"Patients included: {len(df)}")
print(f"Residual disease: {(y_true == 1).sum()}")
print(f"Pathological complete response: {(y_true == 0).sum()}")


# --------------------------------------------------
# 3. ROC CURVES
# --------------------------------------------------

print("\nGenerating ROC curves...")

fig, ax = plt.subplots(figsize=(9, 7))

summary = []

for label, column in MODEL_COLUMNS.items():

    probabilities = df[column].astype(float).to_numpy()

    auc_value = roc_auc_score(y_true, probabilities)

    fpr, tpr, thresholds = roc_curve(
        y_true,
        probabilities
    )

    ax.plot(
        fpr,
        tpr,
        linewidth=2,
        label=f"{label} (AUC = {auc_value:.3f})"
    )

    summary.append({
        "Model": label,
        "ROC_AUC": auc_value,
        "Brier_score": brier_score_loss(
            y_true, probabilities
        ),
        "Log_loss": log_loss(
            y_true, probabilities
        )
    })

ax.plot(
    [0, 1],
    [0, 1],
    linestyle="--",
    label="Random classifier"
)

ax.set_xlabel("False Positive Rate")
ax.set_ylabel("True Positive Rate")
ax.set_title(
    "ROC Curves: Clinical Response Prediction (GSE164458)"
)

ax.legend(loc="lower right", fontsize=9)
ax.grid(alpha=0.25)

fig.tight_layout()

roc_file = OUTPUT_DIR / "clinical_ROC_curves.png"

fig.savefig(roc_file, dpi=300, bbox_inches="tight")
plt.close(fig)


# --------------------------------------------------
# 4. CALIBRATION CURVES
# --------------------------------------------------

print("Generating calibration curves...")

fig, ax = plt.subplots(figsize=(9, 7))

for label, column in MODEL_COLUMNS.items():

    probabilities = df[column].astype(float).to_numpy()

    observed_fraction, mean_predicted = calibration_curve(
        y_true,
        probabilities,
        n_bins=10,
        strategy="quantile"
    )

    ax.plot(
        mean_predicted,
        observed_fraction,
        marker="o",
        linewidth=2,
        label=label
    )

ax.plot(
    [0, 1],
    [0, 1],
    linestyle="--",
    label="Perfect calibration"
)

ax.set_xlabel("Mean Predicted Probability of Residual Disease")
ax.set_ylabel("Observed Fraction of Residual Disease")

ax.set_title(
    "Calibration Curves: Clinical Response Prediction (GSE164458)"
)

ax.legend(loc="upper left", fontsize=9)
ax.grid(alpha=0.25)

fig.tight_layout()

calibration_file = (
    OUTPUT_DIR / "clinical_calibration_curves.png"
)

fig.savefig(
    calibration_file,
    dpi=300,
    bbox_inches="tight"
)

plt.close(fig)


# --------------------------------------------------
# 5. SAVE PERFORMANCE SUMMARY
# --------------------------------------------------

summary_df = pd.DataFrame(summary)

summary_file = (
    OUTPUT_DIR / "clinical_ROC_AUC_summary.csv"
)

summary_df.to_csv(summary_file, index=False)

print("\n" + "=" * 60)
print("CLINICAL MODEL VISUALIZATION SUMMARY")
print("=" * 60)

print(summary_df.to_string(index=False))

print("\nFiles saved:")
print(roc_file)
print(calibration_file)
print(summary_file)

print("\nANALYSIS COMPLETED.")

