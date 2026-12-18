
from pathlib import Path
import warnings

import scanpy as sc
import numpy as np
import pandas as pd

from scipy import sparse
from sklearn.model_selection import train_test_split
from sklearn.feature_selection import SelectKBest, f_classif
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LogisticRegression
from sklearn.ensemble import RandomForestClassifier
from sklearn.svm import LinearSVC
from sklearn.metrics import (
    accuracy_score,
    precision_score,
    recall_score,
    f1_score,
    roc_auc_score,
    classification_report,
    confusion_matrix
)

warnings.filterwarnings("ignore")

ROOT = Path.cwd()
DATA = ROOT / "data" / "GSE163836_prepared.h5ad"
RESULTS = ROOT / "results"
RESULTS.mkdir(exist_ok=True)

RANDOM_STATE = 42
N_FEATURES = 500

print("Loading expression data...")

adata = sc.read_h5ad(DATA)

# Keep only parental and resistant FCIBC02 populations
adata = adata[
    adata.obs["group"].isin(["FCIBC02", "FCIBC02PR"])
].copy()

adata.obs["label"] = (
    adata.obs["group"] == "FCIBC02PR"
).astype(int)

print("\nCell counts:")
print(adata.obs["group"].value_counts())

# Use original counts where available
if "original_counts" in adata.layers:
    adata.X = adata.layers["original_counts"].copy()

# Normalize counts and log-transform
print("\nNormalizing expression...")
sc.pp.normalize_total(adata, target_sum=10000)
sc.pp.log1p(adata)

# Expression matrix
X = adata.X
if sparse.issparse(X):
    X = X.tocsr()
else:
    X = np.asarray(X)

y = adata.obs["label"].to_numpy()
gene_names = np.asarray(adata.var_names)

print("\nExpression matrix:", X.shape)

# Split before supervised feature selection
X_train, X_test, y_train, y_test = train_test_split(
    X,
    y,
    test_size=0.25,
    stratify=y,
    random_state=RANDOM_STATE
)

print("Training cells:", X_train.shape[0])
print("Testing cells:", X_test.shape[0])

# Select informative genes using training data only
k = min(N_FEATURES, X_train.shape[1])

selector = SelectKBest(
    score_func=f_classif,
    k=k
)

X_train_selected = selector.fit_transform(X_train, y_train)
X_test_selected = selector.transform(X_test)

selected_genes = gene_names[selector.get_support()]

print("\nSelected genes:", len(selected_genes))

# Save selected gene list
pd.DataFrame({
    "gene": selected_genes
}).to_csv(
    RESULTS / "FCIBC02_selected_features.csv",
    index=False
)

models = {
    "Logistic Regression": Pipeline([
        ("scale", StandardScaler(with_mean=False)),
        ("model", LogisticRegression(
            max_iter=2000,
            class_weight="balanced",
            random_state=RANDOM_STATE
        ))
    ]),

    "Random Forest": RandomForestClassifier(
        n_estimators=200,
        max_depth=12,
        min_samples_leaf=3,
        class_weight="balanced",
        random_state=RANDOM_STATE,
        n_jobs=-1
    ),

    "Linear SVM": Pipeline([
        ("scale", StandardScaler(with_mean=False)),
        ("model", LinearSVC(
            class_weight="balanced",
            random_state=RANDOM_STATE,
            max_iter=5000
        ))
    ])
}

results = []
feature_importance = []

for name, model in models.items():

    print(f"\nTraining {name}...")

    model.fit(X_train_selected, y_train)

    predictions = model.predict(X_test_selected)

    if hasattr(model, "predict_proba"):
        probabilities = model.predict_proba(
            X_test_selected
        )[:, 1]
    else:
        probabilities = model.decision_function(
            X_test_selected
        )

    auc = roc_auc_score(y_test, probabilities)

    results.append({
        "Model": name,
        "Accuracy": accuracy_score(y_test, predictions),
        "Precision": precision_score(
            y_test, predictions, zero_division=0
        ),
        "Recall": recall_score(
            y_test, predictions, zero_division=0
        ),
        "F1": f1_score(
            y_test, predictions, zero_division=0
        ),
        "ROC_AUC": auc
    })

    print(classification_report(
        y_test,
        predictions,
        target_names=["Parental", "Resistant"],
        zero_division=0
    ))

    print("Confusion matrix:")
    print(confusion_matrix(y_test, predictions))

    # Extract model coefficients or feature importances
    if name == "Logistic Regression":
        importance = np.abs(
            model.named_steps["model"].coef_[0]
        )

    elif name == "Random Forest":
        importance = model.feature_importances_

    else:
        importance = np.abs(
            model.named_steps["model"].coef_[0]
        )

    for gene, score in zip(selected_genes, importance):
        feature_importance.append({
            "Model": name,
            "Gene": gene,
            "Importance": score
        })

# Save results
results_df = pd.DataFrame(results)
results_df.to_csv(
    RESULTS / "FCIBC02_resistance_model_metrics.csv",
    index=False
)

importance_df = pd.DataFrame(feature_importance)
importance_df.to_csv(
    RESULTS / "FCIBC02_resistance_feature_importance.csv",
    index=False
)

# Combined ranking across models
ranking = (
    importance_df
    .groupby("Gene")["Importance"]
    .mean()
    .sort_values(ascending=False)
    .reset_index()
)

ranking.to_csv(
    RESULTS / "FCIBC02_combined_gene_ranking.csv",
    index=False
)

print("\n========== MODEL COMPARISON ==========")
print(results_df.to_string(index=False))

print("\n========== TOP 20 GENES ==========")
print(ranking.head(20).to_string(index=False))

print("\nML TRAINING COMPLETED.")
print("Results saved in:", RESULTS)
