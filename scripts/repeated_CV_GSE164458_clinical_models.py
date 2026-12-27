
from pathlib import Path
import warnings

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from sklearn.compose import ColumnTransformer
from sklearn.impute import SimpleImputer
from sklearn.preprocessing import StandardScaler, OneHotEncoder
from sklearn.pipeline import Pipeline
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import RepeatedStratifiedKFold
from sklearn.metrics import (
    roc_auc_score,
    brier_score_loss,
    log_loss
)

warnings.filterwarnings("ignore", category=FutureWarning)

# ============================================================
# 1. PATHS AND SETTINGS
# ============================================================

BASE_DIR = Path(__file__).resolve().parent.parent

INPUT_FILE = (
    BASE_DIR
    / "results"
    / "GSE164458_Nine_Gene_Analysis"
    / "GSE164458_nine_gene_expression.csv"
)

OUTPUT_DIR = (
    BASE_DIR
    / "results"
    / "GSE164458_Nine_Gene_Analysis"
    / "Repeated_CV"
)

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

RANDOM_STATE = 42
N_SPLITS = 5
N_REPEATS = 10

GENES = [
    "CDK4",
    "DUSP4",
    "JUN",
    "CDK6",
    "DUSP1",
    "FOS",
    "LYN",
    "MAP3K8",
    "PLK2"
]

print("=" * 65)
print("GSE164458 REPEATED CROSS-VALIDATION ANALYSIS")
print("=" * 65)


# ============================================================
# 2. LOAD AND PREPARE DATA
# ============================================================

print("\n[1/6] Loading clinical expression dataset...")

if not INPUT_FILE.exists():
    raise FileNotFoundError(
        f"Dataset not found: {INPUT_FILE}"
    )

df = pd.read_csv(INPUT_FILE)

# Rename actual dataset columns.
df = df.rename(columns={
    "pathologic_complete_response": "response",
    "planned_arm_code": "treatment_arm"
})

required_columns = [
    "sample_id",
    "response",
    "treatment_arm"
] + GENES

missing_columns = [
    col for col in required_columns
    if col not in df.columns
]

if missing_columns:
    raise ValueError(
        f"Missing required columns: {missing_columns}"
    )

df = df[required_columns].copy()

# Remove patients without response labels.
df = df.dropna(
    subset=["sample_id", "response", "treatment_arm"]
).reset_index(drop=True)

# Convert response into binary outcome:
# RD = 1
# pCR = 0

df["response"] = (
    df["response"]
    .astype(str)
    .str.strip()
)

response_map = {
    "RD": 1,
    "pCR": 0
}

df["RD_binary"] = df["response"].map(response_map)

if df["RD_binary"].isna().any():
    unknown = df.loc[
        df["RD_binary"].isna(),
        "response"
    ].unique()

    raise ValueError(
        f"Unexpected response labels: {unknown}"
    )

df["RD_binary"] = df["RD_binary"].astype(int)

# Convert gene expression values to numeric.
for gene in GENES:
    df[gene] = pd.to_numeric(
        df[gene],
        errors="coerce"
    )

# Preserve treatment arm as categorical.
df["treatment_arm"] = (
    df["treatment_arm"]
    .astype(str)
    .str.strip()
)

# Check duplicate patient IDs.
if df["sample_id"].duplicated().any():
    raise ValueError(
        "Duplicate sample IDs found. "
        "Please inspect the dataset before continuing."
    )

X = df[["treatment_arm"] + GENES].copy()
y = df["RD_binary"].to_numpy()

print(f"\nNumber of patients: {len(df)}")

print("\nResponse distribution:")
print(df["response"].value_counts())

print("\nBinary response distribution:")
print(df["RD_binary"].value_counts().sort_index())

print("\nTreatment arm distribution:")
print(df["treatment_arm"].value_counts())

print("\nMissing gene expression values:")
print(df[GENES].isna().sum())


# ============================================================
# 3. DEFINE FIVE CLINICAL MODELS
# ============================================================

print("\n[2/6] Preparing five clinical prediction models...")

MODEL_FEATURES = {
    "Model_1_Treatment_Arm": [],

    "Model_2_Arm_plus_CDK4": [
        "CDK4"
    ],

    "Model_3_Arm_plus_LYN": [
        "LYN"
    ],

    "Model_4_Arm_plus_CDK4_LYN": [
        "CDK4",
        "LYN"
    ],

    "Model_5_Arm_plus_All_Nine_Genes": GENES
}


def build_pipeline(gene_features):

    transformers = [
        (
            "arm",
            Pipeline([
                (
                    "imputer",
                    SimpleImputer(
                        strategy="most_frequent"
                    )
                ),
                (
                    "encoder",
                    OneHotEncoder(
                        handle_unknown="ignore"
                    )
                )
            ]),
            ["treatment_arm"]
        )
    ]

    if len(gene_features) > 0:

        gene_pipeline = Pipeline([
            (
                "imputer",
                SimpleImputer(
                    strategy="median"
                )
            ),
            (
                "scaler",
                StandardScaler()
            )
        ])

        transformers.append(
            (
                "genes",
                gene_pipeline,
                gene_features
            )
        )

    preprocessing = ColumnTransformer(
        transformers=transformers,
        remainder="drop"
    )

    classifier = LogisticRegression(
        C=1.0,
        max_iter=3000,
        solver="liblinear",
        random_state=RANDOM_STATE
    )

    pipeline = Pipeline([
        ("preprocessing", preprocessing),
        ("classifier", classifier)
    ])

    return pipeline


# ============================================================
# 4. REPEATED STRATIFIED 5-FOLD CROSS-VALIDATION
# ============================================================

print("\n[3/6] Starting repeated cross-validation...")

cv = RepeatedStratifiedKFold(
    n_splits=N_SPLITS,
    n_repeats=N_REPEATS,
    random_state=RANDOM_STATE
)

# Generate the same folds for every model.
splits = list(cv.split(X, y))

print(f"Number of repeats: {N_REPEATS}")
print(f"Folds per repeat: {N_SPLITS}")
print(f"Total folds per model: {len(splits)}")
print(
    f"Total model fits: "
    f"{len(splits) * len(MODEL_FEATURES)}"
)

fold_metrics = []
all_predictions = []

for model_name, gene_features in MODEL_FEATURES.items():

    print(f"\nRunning {model_name}...")

    for split_number, (train_idx, test_idx) in enumerate(splits):

        repeat_number = split_number // N_SPLITS + 1
        fold_number = split_number % N_SPLITS + 1

        X_train = X.iloc[train_idx]
        X_test = X.iloc[test_idx]

        y_train = y[train_idx]
        y_test = y[test_idx]

        model = build_pipeline(gene_features)

        # Fit preprocessing and classifier on training data only.
        model.fit(X_train, y_train)

        # Predict probability of residual disease.
        probabilities = model.predict_proba(X_test)[:, 1]

        # Calculate evaluation metrics.
        auc = roc_auc_score(
            y_test,
            probabilities
        )

        brier = brier_score_loss(
            y_test,
            probabilities
        )

        loss = log_loss(
            y_test,
            probabilities,
            labels=[0, 1]
        )

        fold_metrics.append({
            "model": model_name,
            "repeat": repeat_number,
            "fold": fold_number,
            "ROC_AUC": auc,
            "Brier_Score": brier,
            "Log_Loss": loss
        })

        # Save patient-level predictions.
        for position, patient_index in enumerate(test_idx):

            all_predictions.append({
                "model": model_name,
                "repeat": repeat_number,
                "fold": fold_number,
                "sample_id": df.iloc[patient_index]["sample_id"],
                "response": df.iloc[patient_index]["response"],
                "RD_binary": y_test[position],
                "predicted_RD_probability": probabilities[position]
            })

    print(f"Completed {model_name}")


# ============================================================
# 5. AGGREGATE RESULTS
# ============================================================

print("\n[4/6] Aggregating cross-validation results...")

fold_df = pd.DataFrame(fold_metrics)

predictions_df = pd.DataFrame(all_predictions)

# ------------------------------------------------------------
# A. Calculate metrics for each complete repeat.
# Each patient has one out-of-fold prediction per repeat.
# ------------------------------------------------------------

repeat_results = []

for (model_name, repeat_number), group in predictions_df.groupby(
    ["model", "repeat"]
):

    y_true = group["RD_binary"].to_numpy()

    y_prob = group[
        "predicted_RD_probability"
    ].to_numpy()

    repeat_results.append({
        "model": model_name,
        "repeat": repeat_number,
        "ROC_AUC": roc_auc_score(
            y_true,
            y_prob
        ),
        "Brier_Score": brier_score_loss(
            y_true,
            y_prob
        ),
        "Log_Loss": log_loss(
            y_true,
            y_prob,
            labels=[0, 1]
        )
    })

repeat_df = pd.DataFrame(repeat_results)

# ------------------------------------------------------------
# B. Summarize the 10 repeats.
# ------------------------------------------------------------

summary_df = (
    repeat_df
    .groupby("model")
    .agg(
        ROC_AUC_Mean=("ROC_AUC", "mean"),
        ROC_AUC_SD=("ROC_AUC", "std"),
        Brier_Mean=("Brier_Score", "mean"),
        Brier_SD=("Brier_Score", "std"),
        Log_Loss_Mean=("Log_Loss", "mean"),
        Log_Loss_SD=("Log_Loss", "std")
    )
    .reset_index()
)

summary_df = summary_df.sort_values(
    "ROC_AUC_Mean",
    ascending=False
).reset_index(drop=True)

# ------------------------------------------------------------
# C. Average predictions for each patient across repeats.
# ------------------------------------------------------------

patient_level_predictions = (
    predictions_df
    .groupby(
        ["model", "sample_id", "response", "RD_binary"],
        as_index=False
    )
    .agg(
        mean_predicted_RD_probability=(
            "predicted_RD_probability",
            "mean"
        ),
        sd_predicted_RD_probability=(
            "predicted_RD_probability",
            "std"
        ),
        number_of_predictions=(
            "predicted_RD_probability",
            "count"
        )
    )
)

# ------------------------------------------------------------
# D. Calculate metrics using patient-level mean predictions.
# ------------------------------------------------------------

aggregated_results = []

for model_name, group in patient_level_predictions.groupby("model"):

    y_true = group["RD_binary"].to_numpy()

    y_prob = group[
        "mean_predicted_RD_probability"
    ].to_numpy()

    aggregated_results.append({
        "model": model_name,
        "Mean_OOF_ROC_AUC": roc_auc_score(
            y_true,
            y_prob
        ),
        "Mean_OOF_Brier_Score": brier_score_loss(
            y_true,
            y_prob
        ),
        "Mean_OOF_Log_Loss": log_loss(
            y_true,
            y_prob,
            labels=[0, 1]
        )
    })

aggregated_df = pd.DataFrame(aggregated_results)


# ============================================================
# 6. SAVE RESULTS
# ============================================================

print("\n[5/6] Saving results...")

fold_df.to_csv(
    OUTPUT_DIR / "repeated_cv_fold_metrics.csv",
    index=False
)

repeat_df.to_csv(
    OUTPUT_DIR / "repeated_cv_repeat_metrics.csv",
    index=False
)

summary_df.to_csv(
    OUTPUT_DIR / "repeated_cv_summary.csv",
    index=False
)

predictions_df.to_csv(
    OUTPUT_DIR / "repeated_cv_predictions.csv",
    index=False
)

patient_level_predictions.to_csv(
    OUTPUT_DIR / "repeated_cv_patient_mean_predictions.csv",
    index=False
)

aggregated_df.to_csv(
    OUTPUT_DIR / "repeated_cv_aggregated_metrics.csv",
    index=False
)


# ============================================================
# 7. CREATE MODEL COMPARISON PLOT
# ============================================================

print("\n[6/6] Creating comparison plot...")

model_order = summary_df["model"].tolist()

plot_data = [
    repeat_df.loc[
        repeat_df["model"] == model,
        "ROC_AUC"
    ].to_numpy()
    for model in model_order
]

fig, ax = plt.subplots(figsize=(12, 6))

ax.boxplot(
    plot_data,
    tick_labels=model_order,
    showmeans=True
)

ax.set_title(
    "GSE164458: Repeated Stratified 5-Fold CV"
)

ax.set_ylabel("ROC-AUC")
ax.set_xlabel("Clinical Prediction Models")

ax.set_ylim(0.35, 0.85)

plt.xticks(
    rotation=25,
    ha="right"
)

plt.tight_layout()

plt.savefig(
    OUTPUT_DIR / "repeated_cv_model_comparison.png",
    dpi=300,
    bbox_inches="tight"
)

plt.close()


# ============================================================
# 8. PRINT FINAL RESULTS
# ============================================================

print("\n" + "=" * 65)
print("REPEATED CROSS-VALIDATION COMPLETED")
print("=" * 65)

print("\nMODEL PERFORMANCE SUMMARY")
print(
    summary_df.round(4).to_string(index=False)
)

print("\nPATIENT-LEVEL MEAN OOF PERFORMANCE")
print(
    aggregated_df.round(4).to_string(index=False)
)

print("\nOUTPUT DIRECTORY:")
print(OUTPUT_DIR)

print("\nGENERATED FILES:")

for file in sorted(OUTPUT_DIR.iterdir()):
    print(" -", file.name)

print("\nAnalysis completed successfully.")

