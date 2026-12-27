
from pathlib import Path

import numpy as np
import pandas as pd

from sklearn.compose import ColumnTransformer
from sklearn.preprocessing import OneHotEncoder, StandardScaler
from sklearn.impute import SimpleImputer
from sklearn.pipeline import Pipeline
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedKFold
from sklearn.metrics import (
    roc_auc_score,
    brier_score_loss,
    log_loss,
    accuracy_score,
)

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
    / "Clinical_Adjusted_Repeated_CV"
)

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

N_SPLITS = 5
N_REPEATS = 10
RANDOM_STATE = 42

CATEGORICAL_FEATURES = [
    "treatment_arm",
    "pretreatment_lymphnode_stage",
    "ac_planned_schedule",
    "smoking_history",
    "ecog_ps_baseline",
]

GENE_FEATURES = ["CDK4", "LYN"]

# =========================================================
# 2. LOAD AND PREPARE DATA
# =========================================================

print("=" * 70)
print("REPEATED CROSS-VALIDATION: CLINICALLY ADJUSTED MODELS")
print("=" * 70)

df = pd.read_csv(INPUT_FILE)

df = df.rename(columns={
    "pathologic_complete_response": "response",
    "planned_arm_code": "treatment_arm",
})

required_columns = [
    "response",
    *CATEGORICAL_FEATURES,
    *GENE_FEATURES,
]

missing_columns = [
    col for col in required_columns
    if col not in df.columns
]

if missing_columns:
    raise ValueError(
        f"Missing columns: {missing_columns}"
    )

df = df[required_columns].copy()

# Residual disease = 1; pathological complete response = 0.
y = (
    df["response"]
    .astype(str)
    .str.strip()
    .str.upper()
    .map({"RD": 1, "PCR": 0})
)

if y.isna().any():
    raise ValueError("Unexpected response labels found.")

for col in CATEGORICAL_FEATURES:
    df[col] = df[col].astype(str).str.strip()

for gene in GENE_FEATURES:
    df[gene] = pd.to_numeric(df[gene], errors="coerce")

if df.isna().any().any():
    raise ValueError(
        "Missing values detected. Inspect the input before proceeding."
    )

print(f"\nPatients: {len(df)}")
print(f"Residual disease: {(y == 1).sum()}")
print(f"Complete response: {(y == 0).sum()}")

# =========================================================
# 3. DEFINE FOUR MODELS
# =========================================================

clinical_features = CATEGORICAL_FEATURES

model_features = {
    "M1_Clinical_only": clinical_features,

    "M2_Clinical_plus_CDK4":
        clinical_features + ["CDK4"],

    "M3_Clinical_plus_LYN":
        clinical_features + ["LYN"],

    "M4_Clinical_plus_CDK4_LYN":
        clinical_features + ["CDK4", "LYN"],
}

# =========================================================
# 4. PIPELINE FUNCTION
# =========================================================

def build_pipeline(features):

    categorical = [
        col for col in features
        if col in CATEGORICAL_FEATURES
    ]

    genes = [
        col for col in features
        if col in GENE_FEATURES
    ]

    transformers = []

    if categorical:
        categorical_pipeline = Pipeline([
            (
                "imputer",
                SimpleImputer(strategy="most_frequent"),
            ),
            (
                "onehot",
                OneHotEncoder(handle_unknown="ignore"),
            ),
        ])

        transformers.append(
            ("categorical", categorical_pipeline, categorical)
        )

    if genes:
        gene_pipeline = Pipeline([
            (
                "imputer",
                SimpleImputer(strategy="median"),
            ),
            (
                "scaler",
                StandardScaler(),
            ),
        ])

        transformers.append(
            ("genes", gene_pipeline, genes)
        )

    preprocessing = ColumnTransformer(
        transformers=transformers,
        remainder="drop",
    )

    model = Pipeline([
        ("preprocessing", preprocessing),
        (
            "classifier",
            LogisticRegression(
                C=1.0,
                max_iter=3000,
                solver="liblinear",
            ),
        ),
    ])

    return model


# =========================================================
# 5. REPEATED STRATIFIED CROSS-VALIDATION
# =========================================================

fold_results = []
repeat_results = []
prediction_results = []

print("\nStarting repeated cross-validation...")
print(f"Folds per repeat: {N_SPLITS}")
print(f"Number of repeats: {N_REPEATS}")
print(f"Total evaluations per model: {N_SPLITS * N_REPEATS}")

for repeat in range(N_REPEATS):

    print(f"\nRepeat {repeat + 1}/{N_REPEATS}")

    cv = StratifiedKFold(
        n_splits=N_SPLITS,
        shuffle=True,
        random_state=RANDOM_STATE + repeat,
    )

    # All models use the same held-out patients.
    repeat_predictions = {
        name: np.full(len(df), np.nan)
        for name in model_features
    }

    for fold, (train_idx, test_idx) in enumerate(
        cv.split(df, y), start=1
    ):

        y_train = y.iloc[train_idx]
        y_test = y.iloc[test_idx]

        for model_name, features in model_features.items():

            pipeline = build_pipeline(features)

            X_train = df.iloc[train_idx][features]
            X_test = df.iloc[test_idx][features]

            pipeline.fit(X_train, y_train)

            probabilities = pipeline.predict_proba(
                X_test
            )[:, 1]

            predictions = (
                probabilities >= 0.5
            ).astype(int)

            repeat_predictions[model_name][test_idx] = (
                probabilities
            )

            fold_results.append({
                "Repeat": repeat + 1,
                "Fold": fold,
                "Model": model_name,
                "N_Test": len(test_idx),
                "ROC_AUC": roc_auc_score(
                    y_test, probabilities
                ),
                "Brier_Score": brier_score_loss(
                    y_test, probabilities
                ),
                "Log_Loss": log_loss(
                    y_test,
                    probabilities,
                    labels=[0, 1],
                ),
                "Accuracy": accuracy_score(
                    y_test, predictions
                ),
            })

    # Every patient receives one held-out prediction per repeat.
    for model_name, probabilities in repeat_predictions.items():

        if np.isnan(probabilities).any():
            raise RuntimeError(
                f"Missing predictions in {model_name}, "
                f"repeat {repeat + 1}"
            )

        repeat_results.append({
            "Repeat": repeat + 1,
            "Model": model_name,
            "ROC_AUC": roc_auc_score(y, probabilities),
            "Brier_Score": brier_score_loss(
                y, probabilities
            ),
            "Log_Loss": log_loss(
                y, probabilities, labels=[0, 1]
            ),
            "Accuracy": accuracy_score(
                y,
                (probabilities >= 0.5).astype(int),
            ),
        })

        for i, probability in enumerate(probabilities):

            prediction_results.append({
                "Repeat": repeat + 1,
                "Model": model_name,
                "Patient_Index": i,
                "Actual_RD": int(y.iloc[i]),
                "Predicted_RD_Probability": probability,
            })

# =========================================================
# 6. SAVE RESULTS
# =========================================================

fold_df = pd.DataFrame(fold_results)
repeat_df = pd.DataFrame(repeat_results)
prediction_df = pd.DataFrame(prediction_results)

fold_df.to_csv(
    OUTPUT_DIR / "clinical_adjusted_fold_metrics.csv",
    index=False,
)

repeat_df.to_csv(
    OUTPUT_DIR / "clinical_adjusted_repeat_metrics.csv",
    index=False,
)

prediction_df.to_csv(
    OUTPUT_DIR / "clinical_adjusted_repeat_predictions.csv",
    index=False,
)

# =========================================================
# 7. SUMMARY: MEAN AND STANDARD DEVIATION
# =========================================================

summary = (
    repeat_df
    .groupby("Model")
    .agg({
        "ROC_AUC": ["mean", "std"],
        "Brier_Score": ["mean", "std"],
        "Log_Loss": ["mean", "std"],
        "Accuracy": ["mean", "std"],
    })
)

summary.columns = [
    f"{metric}_{stat}"
    for metric, stat in summary.columns
]

summary = summary.reset_index()

summary.to_csv(
    OUTPUT_DIR / "clinical_adjusted_repeated_CV_summary.csv",
    index=False,
)

# =========================================================
# 8. PAIRED COMPARISON ACROSS THE SAME REPEATS
# =========================================================

wide = repeat_df.pivot(
    index="Repeat",
    columns="Model",
    values=["ROC_AUC", "Brier_Score", "Log_Loss"],
)

reference = "M4_Clinical_plus_CDK4_LYN"

comparison_rows = []

comparators = [
    "M1_Clinical_only",
    "M2_Clinical_plus_CDK4",
    "M3_Clinical_plus_LYN",
]

for comparator in comparators:

    row = {"Comparator": comparator}

    for metric in [
        "ROC_AUC",
        "Brier_Score",
        "Log_Loss",
    ]:

        # Positive AUC difference favours the combined model.
        # Negative Brier/log-loss differences favour the combined model.
        differences = (
            wide[(metric, reference)]
            - wide[(metric, comparator)]
        )

        row[f"{metric}_Difference_M4_minus_Comparator"] = (
            differences.mean()
        )

        row[f"{metric}_Repeats_M4_Better"] = (
            int((differences > 0).sum())
            if metric == "ROC_AUC"
            else int((differences < 0).sum())
        )

    comparison_rows.append(row)

paired_comparison = pd.DataFrame(comparison_rows)

paired_comparison.to_csv(
    OUTPUT_DIR / "clinical_adjusted_paired_comparison.csv",
    index=False,
)

# =========================================================
# 9. PRINT RESULTS
# =========================================================

print("\n" + "=" * 70)
print("REPEATED CROSS-VALIDATION SUMMARY")
print("=" * 70)

print(summary.round(4).to_string(index=False))

print("\n" + "=" * 70)
print("PAIRED MODEL COMPARISON")
print("=" * 70)

print(paired_comparison.round(4).to_string(index=False))

print("\n" + "=" * 70)
print("ANALYSIS COMPLETED")
print("=" * 70)

print(f"\nResults saved to:\n{OUTPUT_DIR}")
print("\nImportant: repeated CV is internal validation,")
print("not independent external validation.")
