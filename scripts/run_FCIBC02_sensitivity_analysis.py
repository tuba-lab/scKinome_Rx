
from pathlib import Path
import warnings

import scanpy as sc
import numpy as np
import pandas as pd

from scipy import sparse
from sklearn.model_selection import train_test_split
from sklearn.feature_selection import SelectKBest, f_classif
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import (
    accuracy_score,
    balanced_accuracy_score,
    precision_score,
    recall_score,
    f1_score,
    roc_auc_score,
    confusion_matrix
)

warnings.filterwarnings("ignore")

# --------------------------------------------------
# SETTINGS
# --------------------------------------------------

ROOT = Path.cwd()

DATA = ROOT / "data" / "GSE163836_prepared.h5ad"
RESULTS = ROOT / "results"

OUT = RESULTS / "Sensitivity_Analysis_FCIBC02"
OUT.mkdir(parents=True, exist_ok=True)

RANDOM_STATE = 42
N_FEATURES = 500

KINASE_CANDIDATES = [
    "LYN", "CDK4", "CDK6", "MAP3K8", "PLK2",
    "PRKDC", "EGFR", "WEE1", "CSNK2A2",
    "DAPK1", "INSR", "IGF1R", "RAF1", "AKT2",
    "CDK7", "AURKB", "RPS6KB2", "DUSP1",
    "DUSP4", "MAPKAP1", "PPP1CA", "PPP2R1A"
]

print("=" * 65)
print("FCIBC02 SENSITIVITY ANALYSIS")
print("=" * 65)

# --------------------------------------------------
# LOAD DATA
# --------------------------------------------------

print("\nLoading expression data...")

adata = sc.read_h5ad(DATA)

adata = adata[
    adata.obs["group"].isin(["FCIBC02", "FCIBC02PR"])
].copy()

adata.obs["label"] = (
    adata.obs["group"] == "FCIBC02PR"
).astype(int)

print("\nCell counts:")
print(adata.obs["group"].value_counts())

# Use original counts
if "original_counts" in adata.layers:
    adata.X = adata.layers["original_counts"].copy()

# Normalize and log-transform
print("\nNormalizing expression...")

sc.pp.normalize_total(adata, target_sum=10000)
sc.pp.log1p(adata)

X = adata.X
if sparse.issparse(X):
    X = X.tocsr()
else:
    X = np.asarray(X)

y = adata.obs["label"].to_numpy()
gene_names = np.asarray(adata.var_names).astype(str)

print("Full expression matrix:", X.shape)

# --------------------------------------------------
# ONE FIXED TRAIN / TEST SPLIT FOR ALL MODELS
# --------------------------------------------------

print("\nCreating fixed train/test split...")

indices = np.arange(len(y))

train_idx, test_idx = train_test_split(
    indices,
    test_size=0.25,
    stratify=y,
    random_state=RANDOM_STATE
)

y_train = y[train_idx]
y_test = y[test_idx]

print("Training cells:", len(train_idx))
print("Testing cells:", len(test_idx))

# --------------------------------------------------
# DEFINE THREE FEATURE SETS
# --------------------------------------------------

is_mito = np.char.startswith(
    np.char.upper(gene_names), "MT-"
)

upper_genes = np.char.upper(gene_names)

is_ribosomal = (
    np.char.startswith(upper_genes, "RPL") |
    np.char.startswith(upper_genes, "RPS")
)

feature_masks = {
    "Original_All_Genes": np.ones(
        len(gene_names), dtype=bool
    ),

    "Without_Mitochondrial": ~is_mito,

    "Without_Mitochondrial_and_Ribosomal": (
        ~is_mito & ~is_ribosomal
    )
}

print("\nFeature filtering:")
print("Total genes:", len(gene_names))
print("Mitochondrial genes:", int(is_mito.sum()))
print("Ribosomal genes:", int(is_ribosomal.sum()))
print(
    "Genes after removing both:",
    int(feature_masks[
        "Without_Mitochondrial_and_Ribosomal"
    ].sum())
)

# --------------------------------------------------
# TRAIN AND EVALUATE EACH MODEL
# --------------------------------------------------

all_metrics = []
all_importance = []
all_candidate_results = []

for model_name, feature_mask in feature_masks.items():

    print("\n" + "=" * 65)
    print("RUNNING:", model_name)
    print("=" * 65)

    current_genes = gene_names[feature_mask]
    current_X = X[:, feature_mask]

    if sparse.issparse(current_X):
        current_X = current_X.tocsr()

    X_train = current_X[train_idx]
    X_test = current_X[test_idx]

    # Feature selection is fitted on training data only
    k = min(N_FEATURES, X_train.shape[1])

    selector = SelectKBest(
        score_func=f_classif,
        k=k
    )

    X_train_selected = selector.fit_transform(
        X_train, y_train
    )

    X_test_selected = selector.transform(X_test)

    selected_genes = current_genes[
        selector.get_support()
    ]

    print("Available genes:", len(current_genes))
    print("Selected genes:", len(selected_genes))

    # Same Random Forest settings as original analysis
    model = RandomForestClassifier(
        n_estimators=200,
        max_depth=12,
        min_samples_leaf=3,
        class_weight="balanced",
        random_state=RANDOM_STATE,
        n_jobs=-1
    )

    print("Training Random Forest...")

    model.fit(X_train_selected, y_train)

    predictions = model.predict(X_test_selected)
    probabilities = model.predict_proba(
        X_test_selected
    )[:, 1]

    auc = roc_auc_score(y_test, probabilities)

    metrics = {
        "Model": model_name,
        "Available_Genes": len(current_genes),
        "Selected_Genes": len(selected_genes),
        "Accuracy": accuracy_score(y_test, predictions),
        "Balanced_Accuracy": balanced_accuracy_score(
            y_test, predictions
        ),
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
    }

    all_metrics.append(metrics)

    print("\nPerformance:")
    for key, value in metrics.items():
        print(f"{key}: {value}")

    print("\nConfusion matrix:")
    print(confusion_matrix(y_test, predictions))

    # --------------------------------------------------
    # FEATURE IMPORTANCE
    # --------------------------------------------------

    importance_df = pd.DataFrame({
        "Gene": selected_genes,
        "Importance": model.feature_importances_
    })

    importance_df = importance_df.sort_values(
        "Importance", ascending=False
    ).reset_index(drop=True)

    importance_df["Rank"] = (
        np.arange(len(importance_df)) + 1
    )

    importance_df["Model"] = model_name

    all_importance.append(importance_df)

    importance_df.to_csv(
        OUT / f"{model_name}_gene_importance.csv",
        index=False
    )

    print("\nTop 15 genes:")
    print(
        importance_df.head(15)[
            ["Gene", "Importance"]
        ].to_string(index=False)
    )

    # --------------------------------------------------
    # KINASE CANDIDATE COMPARISON
    # --------------------------------------------------

    candidate_df = pd.DataFrame({
        "Gene": KINASE_CANDIDATES
    })

    candidate_df["Model"] = model_name

    candidate_df = candidate_df.merge(
        importance_df[["Gene", "Importance", "Rank"]],
        on="Gene",
        how="left"
    )

    candidate_df["Selected"] = (
        candidate_df["Importance"].notna()
    )

    all_candidate_results.append(candidate_df)

    print("\nKinase candidate importance:")

    print(
        candidate_df.sort_values(
            "Importance",
            ascending=False,
            na_position="last"
        ).to_string(index=False)
    )

# --------------------------------------------------
# SAVE COMBINED RESULTS
# --------------------------------------------------

metrics_df = pd.DataFrame(all_metrics)

metrics_df.to_csv(
    OUT / "FCIBC02_sensitivity_model_comparison.csv",
    index=False
)

importance_combined = pd.concat(
    all_importance,
    ignore_index=True
)

importance_combined.to_csv(
    OUT / "FCIBC02_all_gene_importance.csv",
    index=False
)

candidate_combined = pd.concat(
    all_candidate_results,
    ignore_index=True
)

candidate_combined.to_csv(
    OUT / "FCIBC02_kinase_candidate_comparison.csv",
    index=False
)

# --------------------------------------------------
# PIVOT TABLE FOR KINASE CANDIDATES
# --------------------------------------------------

candidate_pivot = candidate_combined.pivot(
    index="Gene",
    columns="Model",
    values="Importance"
).reset_index()

candidate_pivot.to_csv(
    OUT / "FCIBC02_kinase_importance_pivot.csv",
    index=False
)

# --------------------------------------------------
# FINAL SUMMARY
# --------------------------------------------------

print("\n" + "=" * 65)
print("FINAL MODEL COMPARISON")
print("=" * 65)

print(
    metrics_df[
        [
            "Model",
            "Available_Genes",
            "Selected_Genes",
            "Accuracy",
            "Balanced_Accuracy",
            "ROC_AUC"
        ]
    ].to_string(index=False)
)

print("\nKINASE IMPORTANCE COMPARISON")

print(candidate_pivot.to_string(index=False))

print("\nResults saved in:")
print(OUT)

print("\nGenerated files:")
for file in sorted(OUT.iterdir()):
    print("-", file.name)

print("\nSENSITIVITY ANALYSIS COMPLETED.")
print(
    "\nInterpretation warning: all three models use "
    "the same cell-level split and the same potentially "
    "confounded samples. Their test metrics are exploratory, "
    "not independent biological validation."
)
