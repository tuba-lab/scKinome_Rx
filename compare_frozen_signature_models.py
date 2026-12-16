
from pathlib import Path

import numpy as np
import pandas as pd

from sklearn.compose import ColumnTransformer
from sklearn.preprocessing import StandardScaler, OneHotEncoder
from sklearn.pipeline import Pipeline
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedKFold, cross_val_predict
from sklearn.metrics import roc_auc_score, brier_score_loss, log_loss

ROOT = Path.cwd()
RESULTS = ROOT / "results"

INPUT = RESULTS / "GSE164458_frozen_six_gene_expression.csv"

GENES = ["CDK4", "DUSP4", "JUN", "CDK6", "DUSP1", "FOS"]
ARM = "planned_arm_code"
OUTCOME = "pathologic_complete_response"

if not INPUT.exists():
    raise FileNotFoundError(f"File not found: {INPUT}")

df = pd.read_csv(INPUT)

required = [OUTCOME, ARM, *GENES]
missing = [c for c in required if c not in df.columns]
if missing:
    raise ValueError(
        f"Missing columns: {missing}\nAvailable: {df.columns.tolist()}"
    )

df = df[required].copy()
df = df[df[OUTCOME].isin(["RD", "pCR"])].copy()

# RD = 1; pCR = 0
y = (df[OUTCOME] == "RD").astype(int)

for gene in GENES:
    df[gene] = pd.to_numeric(df[gene], errors="coerce")

if df[ARM].isna().any():
    raise ValueError("Treatment-arm labels contain missing values.")

# Use identical folds for all three models.
cv = StratifiedKFold(
    n_splits=5,
    shuffle=True,
    random_state=42,
)

models = {
    "Treatment arm only": [],
    "Treatment arm + CDK4": ["CDK4"],
    "Treatment arm + six genes": GENES,
}

results = []
predictions = pd.DataFrame({
    "observed_RD": y.to_numpy()
}, index=df.index)

for model_name, genes in models.items():
    categorical = [ARM]
    numeric = genes

    transformers = [
        (
            "arm",
            OneHotEncoder(handle_unknown="ignore"),
            categorical,
        )
    ]

    if numeric:
        transformers.append(
            (
                "genes",
                Pipeline([
                    ("imputer", SimpleImputer(strategy="median")),
                    ("scale", StandardScaler()),
                ]),
                numeric,
            )
        )

    preprocess = ColumnTransformer(transformers=transformers)

    model = Pipeline([
        ("preprocess", preprocess),
        ("logistic", LogisticRegression(
            max_iter=5000,
            C=1.0,
        )),
    ])

    columns = categorical + numeric
    X = df[columns]

    probabilities = cross_val_predict(
        model,
        X,
        y,
        cv=cv,
        method="predict_proba",
    )[:, 1]

    predictions[model_name] = probabilities

    results.append({
        "model": model_name,
        "n_patients": len(y),
        "cross_validated_ROC_AUC": roc_auc_score(
            y, probabilities
        ),
        "cross_validated_Brier_score": brier_score_loss(
            y, probabilities
        ),
        "cross_validated_log_loss": log_loss(
            y, probabilities,
        ),
    })

results_df = pd.DataFrame(results)

results_df.to_csv(
    RESULTS / "frozen_signature_model_comparison.csv",
    index=False,
)

predictions.to_csv(
    RESULTS / "frozen_signature_oof_predictions.csv",
    index=True,
    index_label="original_row_index",
)

print("\n=== FIVE-FOLD CROSS-VALIDATED MODEL COMPARISON ===")
print(results_df.round(4).to_string(index=False))

print("\nSaved:")
print(RESULTS / "frozen_signature_model_comparison.csv")
print(RESULTS / "frozen_signature_oof_predictions.csv")

print(
    "\nImportant: these are internal cross-validation estimates "
    "from a cohort already used in earlier analyses, not "
    "independent external validation. Interpret differences "
    "cautiously; this comparison alone does not establish "
    "clinical utility."
)
