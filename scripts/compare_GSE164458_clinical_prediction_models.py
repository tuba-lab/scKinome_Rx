
from pathlib import Path
import warnings

import numpy as np
import pandas as pd

from sklearn.compose import ColumnTransformer
from sklearn.preprocessing import OneHotEncoder, StandardScaler
from sklearn.pipeline import Pipeline
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedKFold
from sklearn.metrics import (
    roc_auc_score,
    brier_score_loss,
    log_loss
)

warnings.filterwarnings("ignore", category=FutureWarning)

# ============================================================
# 1. PATHS AND CONFIGURATION
# ============================================================

ROOT = Path(__file__).resolve().parents[1]

INPUT_FILE = (
    ROOT / "results" / "GSE164458_Nine_Gene_Analysis"
    / "GSE164458_nine_gene_expression.csv"
)

OUTPUT_DIR = ROOT / "results" / "GSE164458_Nine_Gene_Analysis"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

ARM = "planned_arm_code"
OUTCOME = "pathologic_complete_response"

GENES = [
    "CDK4", "DUSP4", "JUN",
    "CDK6", "DUSP1", "FOS",
    "LYN", "MAP3K8", "PLK2"
]

# Outcome: RD = 1, pCR = 0
N_SPLITS = 5
RANDOM_STATE = 42
N_BOOTSTRAPS = 2000

MODELS = {
    "Model_1_Treatment_Arm": [],
    "Model_2_Arm_plus_CDK4": ["CDK4"],
    "Model_3_Arm_plus_LYN": ["LYN"],
    "Model_4_Arm_plus_CDK4_LYN": ["CDK4", "LYN"],
    "Model_5_Arm_plus_All_Nine_Genes": GENES
}

# ============================================================
# 2. LOAD AND VALIDATE DATA
# ============================================================

print("\nLoading clinical dataset...")

df = pd.read_csv(INPUT_FILE)

required = [ARM, OUTCOME] + GENES
missing = [c for c in required if c not in df.columns]

if missing:
    raise ValueError(f"Missing required columns: {missing}")

df = df[df[OUTCOME].isin(["RD", "pCR"])].copy()
df = df.dropna(subset=[ARM, OUTCOME] + GENES)

df["RD_binary"] = (df[OUTCOME] == "RD").astype(int)

for gene in GENES:
    df[gene] = pd.to_numeric(df[gene], errors="coerce")

df = df.dropna(subset=GENES).reset_index(drop=True)

X_arm = df[[ARM]].copy()
y = df["RD_binary"].to_numpy()

print("Patients included:", len(df))
print("RD:", int((y == 1).sum()))
print("pCR:", int((y == 0).sum()))
print("Treatment arms:")
print(df[ARM].value_counts())

# ============================================================
# 3. MODEL BUILDER
# ============================================================

def build_model(genes):

    numeric_features = list(genes)
    categorical_features = [ARM]

    transformers = [
        (
            "arm",
            OneHotEncoder(handle_unknown="ignore"),
            categorical_features
        )
    ]

    if numeric_features:
        numeric_pipeline = Pipeline([
            ("imputer", SimpleImputer(strategy="median")),
            ("scaler", StandardScaler())
        ])

        transformers.append(
            ("genes", numeric_pipeline, numeric_features)
        )

    preprocessing = ColumnTransformer(
        transformers=transformers,
        remainder="drop"
    )

    model = Pipeline([
        ("preprocessing", preprocessing),
        (
            "classifier",
            LogisticRegression(
                C=1.0,
                max_iter=3000,
                solver="liblinear",
                random_state=RANDOM_STATE
            )
        )
    ])

    return model

# ============================================================
# 4. FIVE-FOLD STRATIFIED CROSS-VALIDATION
# ============================================================

print("\nStarting five-fold cross-validation...")

cv = StratifiedKFold(
    n_splits=N_SPLITS,
    shuffle=True,
    random_state=RANDOM_STATE
)

oof_predictions = pd.DataFrame({
    "sample_id": df["sample_id"],
    "response": df[OUTCOME],
    "RD_binary": y,
    "treatment_arm": df[ARM]
})

metrics = []

for model_name, genes in MODELS.items():

    print("\n" + "=" * 60)
    print("Running:", model_name)
    print("Genes:", genes if genes else "None (treatment arm only)")

    probabilities = np.full(len(df), np.nan)
    fold_numbers = np.full(len(df), -1)

    for fold, (train_idx, test_idx) in enumerate(cv.split(df, y), 1):

        train_df = df.iloc[train_idx]
        test_df = df.iloc[test_idx]

        features = [ARM] + genes

        X_train = train_df[features].copy()
        X_test = test_df[features].copy()

        y_train = y[train_idx]

        estimator = build_model(genes)

        estimator.fit(X_train, y_train)

        fold_probabilities = estimator.predict_proba(X_test)[:, 1]

        probabilities[test_idx] = fold_probabilities
        fold_numbers[test_idx] = fold

        print(
            f"Fold {fold}: "
            f"train={len(train_idx)}, "
            f"test={len(test_idx)}"
        )

    if np.isnan(probabilities).any():
        raise RuntimeError(
            f"Missing out-of-fold predictions for {model_name}"
        )

    auc = roc_auc_score(y, probabilities)
    brier = brier_score_loss(y, probabilities)
    loss = log_loss(y, probabilities, labels=[0, 1])

    metrics.append({
        "Model": model_name,
        "Genes": ", ".join(genes) if genes else "None",
        "N": len(df),
        "ROC_AUC": auc,
        "Brier_score": brier,
        "Log_loss": loss
    })

    oof_predictions[model_name] = probabilities
    oof_predictions[model_name + "_fold"] = fold_numbers

    print(f"OOF ROC-AUC: {auc:.4f}")
    print(f"OOF Brier score: {brier:.4f}")
    print(f"OOF Log loss: {loss:.4f}")

# ============================================================
# 5. SAVE MODEL METRICS AND PREDICTIONS
# ============================================================

metrics_df = pd.DataFrame(metrics)

metrics_df.to_csv(
    OUTPUT_DIR / "clinical_prediction_model_comparison.csv",
    index=False
)

oof_predictions.to_csv(
    OUTPUT_DIR / "clinical_prediction_oof_predictions.csv",
    index=False
)

# ============================================================
# 6. PAIRED STRATIFIED BOOTSTRAP COMPARISONS
# ============================================================

print("\nRunning paired bootstrap comparisons...")

rng = np.random.default_rng(RANDOM_STATE)

comparison_pairs = [
    (
        "Model_1_Treatment_Arm",
        "Model_2_Arm_plus_CDK4"
    ),
    (
        "Model_1_Treatment_Arm",
        "Model_3_Arm_plus_LYN"
    ),
    (
        "Model_1_Treatment_Arm",
        "Model_4_Arm_plus_CDK4_LYN"
    ),
    (
        "Model_1_Treatment_Arm",
        "Model_5_Arm_plus_All_Nine_Genes"
    ),
    (
        "Model_4_Arm_plus_CDK4_LYN",
        "Model_5_Arm_plus_All_Nine_Genes"
    )
]

class_0 = np.where(y == 0)[0]
class_1 = np.where(y == 1)[0]

bootstrap_rows = []

for reference, candidate in comparison_pairs:

    print(f"Comparing {candidate} against {reference}")

    auc_differences = []
    brier_differences = []
    logloss_differences = []

    p_ref = oof_predictions[reference].to_numpy()
    p_new = oof_predictions[candidate].to_numpy()

    for _ in range(N_BOOTSTRAPS):

        # Stratified paired resampling:
        # preserve both response classes and use identical
        # sampled patients for both models.
        sampled_0 = rng.choice(
            class_0, size=len(class_0), replace=True
        )
        sampled_1 = rng.choice(
            class_1, size=len(class_1), replace=True
        )

        idx = np.concatenate([sampled_0, sampled_1])
        y_boot = y[idx]

        auc_ref = roc_auc_score(y_boot, p_ref[idx])
        auc_new = roc_auc_score(y_boot, p_new[idx])

        brier_ref = brier_score_loss(y_boot, p_ref[idx])
        brier_new = brier_score_loss(y_boot, p_new[idx])

        loss_ref = log_loss(
            y_boot, p_ref[idx], labels=[0, 1]
        )
        loss_new = log_loss(
            y_boot, p_new[idx], labels=[0, 1]
        )

        auc_differences.append(auc_new - auc_ref)
        brier_differences.append(brier_new - brier_ref)
        logloss_differences.append(loss_new - loss_ref)

    def interval(values):
        return np.percentile(values, [2.5, 97.5])

    auc_ci = interval(auc_differences)
    brier_ci = interval(brier_differences)
    loss_ci = interval(logloss_differences)

    bootstrap_rows.append({
        "Reference_Model": reference,
        "Candidate_Model": candidate,

        "AUC_difference_candidate_minus_reference":
            np.mean(auc_differences),

        "AUC_CI_lower": auc_ci[0],
        "AUC_CI_upper": auc_ci[1],

        "Brier_difference_candidate_minus_reference":
            np.mean(brier_differences),

        "Brier_CI_lower": brier_ci[0],
        "Brier_CI_upper": brier_ci[1],

        "Logloss_difference_candidate_minus_reference":
            np.mean(logloss_differences),

        "Logloss_CI_lower": loss_ci[0],
        "Logloss_CI_upper": loss_ci[1],

        "Bootstrap_fraction_AUC_improved":
            np.mean(np.array(auc_differences) > 0),

        "Bootstrap_iterations": N_BOOTSTRAPS
    })

bootstrap_df = pd.DataFrame(bootstrap_rows)

bootstrap_df.to_csv(
    OUTPUT_DIR / "clinical_prediction_paired_bootstrap.csv",
    index=False
)

# ============================================================
# 7. PRINT FINAL RESULTS
# ============================================================

print("\n" + "=" * 70)
print("FINAL CLINICAL PREDICTION MODEL COMPARISON")
print("=" * 70)

print(
    metrics_df.to_string(
        index=False,
        float_format=lambda x: f"{x:.4f}"
    )
)

print("\n" + "=" * 70)
print("PAIRED BOOTSTRAP COMPARISONS")
print("=" * 70)

print(
    bootstrap_df[
        [
            "Reference_Model",
            "Candidate_Model",
            "AUC_difference_candidate_minus_reference",
            "AUC_CI_lower",
            "AUC_CI_upper",
            "Brier_difference_candidate_minus_reference",
            "Bootstrap_fraction_AUC_improved"
        ]
    ].to_string(
        index=False,
        float_format=lambda x: f"{x:.4f}"
    )
)

print("\nFiles saved:")
print(OUTPUT_DIR / "clinical_prediction_model_comparison.csv")
print(OUTPUT_DIR / "clinical_prediction_oof_predictions.csv")
print(OUTPUT_DIR / "clinical_prediction_paired_bootstrap.csv")

print("\nANALYSIS COMPLETED.")

print(
    "\nInterpretation reminder: bootstrap intervals are calculated "
    "from fixed out-of-fold predictions. They do not include the "
    "uncertainty from retraining the entire cross-validation procedure."
)
