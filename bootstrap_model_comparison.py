
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score, brier_score_loss

ROOT = Path.cwd()
RESULTS = ROOT / "results"

INPUT = RESULTS / "frozen_signature_oof_predictions.csv"
OUTPUT = RESULTS / "frozen_signature_bootstrap_comparison.csv"

N_BOOTSTRAPS = 5000
SEED = 42

BASELINE = "Treatment arm only"
CDK4_MODEL = "Treatment arm + CDK4"
SIX_GENE_MODEL = "Treatment arm + six genes"

if not INPUT.exists():
    raise FileNotFoundError(f"Missing prediction file: {INPUT}")

df = pd.read_csv(INPUT)

required = [
    "observed_RD",
    BASELINE,
    CDK4_MODEL,
    SIX_GENE_MODEL,
]
missing = [c for c in required if c not in df.columns]

if missing:
    raise ValueError(
        f"Missing columns: {missing}\n"
        f"Available columns: {df.columns.tolist()}"
    )

df = df[required].dropna().reset_index(drop=True)

y = df["observed_RD"].astype(int).to_numpy()

if set(np.unique(y)) != {0, 1}:
    raise ValueError("Both outcome classes (pCR and RD) are required.")

probabilities = {
    name: df[name].to_numpy(dtype=float)
    for name in [BASELINE, CDK4_MODEL, SIX_GENE_MODEL]
}

for name, p in probabilities.items():
    if not np.isfinite(p).all() or ((p < 0) | (p > 1)).any():
        raise ValueError(f"Invalid predicted probabilities in {name}.")

# Point estimates from the existing out-of-fold predictions.
def metrics(y_true, p):
    return {
        "auc": roc_auc_score(y_true, p),
        "brier": brier_score_loss(y_true, p),
    }

point = {
    name: metrics(y, p)
    for name, p in probabilities.items()
}

comparisons = [
    {
        "comparison": "CDK4 vs treatment-arm baseline",
        "model_A": BASELINE,
        "model_B": CDK4_MODEL,
    },
    {
        "comparison": "Six genes vs CDK4",
        "model_A": CDK4_MODEL,
        "model_B": SIX_GENE_MODEL,
    },
]

rng = np.random.default_rng(SEED)
n = len(y)
rows = []

print(f"Patients: {n}")
print(f"Bootstrap repetitions: {N_BOOTSTRAPS}")
print("Resampling paired patient predictions...")

for comp in comparisons:
    a = comp["model_A"]
    b = comp["model_B"]

    auc_diffs = []
    brier_improvements = []

    for _ in range(N_BOOTSTRAPS):
        idx = rng.integers(0, n, size=n)
        y_boot = y[idx]

        # Skip a sample if it contains only one outcome class.
        if np.unique(y_boot).size < 2:
            continue

        pa = probabilities[a][idx]
        pb = probabilities[b][idx]

        # Positive AUC difference means model B is better.
        auc_diffs.append(
            roc_auc_score(y_boot, pb)
            - roc_auc_score(y_boot, pa)
        )

        # Positive Brier improvement means model B is better.
        brier_improvements.append(
            brier_score_loss(y_boot, pa)
            - brier_score_loss(y_boot, pb)
        )

    auc_diffs = np.asarray(auc_diffs)
    brier_improvements = np.asarray(brier_improvements)

    auc_ci = np.percentile(auc_diffs, [2.5, 97.5])
    brier_ci = np.percentile(brier_improvements, [2.5, 97.5])

    rows.append({
        "comparison": comp["comparison"],
        "AUC_model_A": point[a]["auc"],
        "AUC_model_B": point[b]["auc"],
        "AUC_difference_B_minus_A": (
            point[b]["auc"] - point[a]["auc"]
        ),
        "AUC_difference_CI95_low": auc_ci[0],
        "AUC_difference_CI95_high": auc_ci[1],
        "bootstrap_fraction_AUC_improvement": np.mean(
            auc_diffs > 0
        ),
        "Brier_model_A": point[a]["brier"],
        "Brier_model_B": point[b]["brier"],
        "Brier_improvement_A_minus_B": (
            point[a]["brier"] - point[b]["brier"]
        ),
        "Brier_improvement_CI95_low": brier_ci[0],
        "Brier_improvement_CI95_high": brier_ci[1],
        "valid_bootstrap_repetitions": len(auc_diffs),
    })

result = pd.DataFrame(rows)
result.to_csv(OUTPUT, index=False)

print("\n=== PAIRED BOOTSTRAP RESULTS ===")
print(result.round(4).to_string(index=False))

print("\nSaved:")
print(OUTPUT)

print(
    "\nInterpretation:\n"
    "- Positive AUC difference means model B has higher AUC.\n"
    "- Positive Brier improvement means model B has lower Brier score.\n"
    "- If a 95% confidence interval includes zero, the data do not "
    "clearly establish an improvement at the 5% level using this "
    "bootstrap interval.\n"
    "- These intervals quantify uncertainty in the existing "
    "out-of-fold predictions. They do not include full model-training "
    "uncertainty or constitute independent external validation."
)
