
from pathlib import Path
import warnings

import scanpy as sc
import numpy as np
import pandas as pd
import shap
import matplotlib.pyplot as plt

from scipy import sparse
from sklearn.model_selection import train_test_split
from sklearn.feature_selection import SelectKBest, f_classif
from sklearn.ensemble import RandomForestClassifier

warnings.filterwarnings("ignore")

# --------------------------------------------------
# PATHS AND SETTINGS
# --------------------------------------------------

ROOT = Path.cwd()

DATA = ROOT / "data" / "GSE163836_prepared.h5ad"
RESULTS = ROOT / "results"

OUT = RESULTS / "SHAP_FCIBC02"
OUT.mkdir(parents=True, exist_ok=True)

RANDOM_STATE = 42
N_FEATURES = 500
N_EXPLAIN = 300
N_BACKGROUND = 100

print("=" * 60)
print("FCIBC02 RANDOM FOREST SHAP ANALYSIS")
print("=" * 60)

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
gene_names = np.asarray(adata.var_names)

# --------------------------------------------------
# TRAIN / TEST SPLIT
# --------------------------------------------------

print("\nSplitting data...")

X_train, X_test, y_train, y_test = train_test_split(
    X,
    y,
    test_size=0.25,
    stratify=y,
    random_state=RANDOM_STATE
)

# --------------------------------------------------
# FEATURE SELECTION
# --------------------------------------------------

print("\nSelecting 500 genes...")

selector = SelectKBest(
    score_func=f_classif,
    k=min(N_FEATURES, X_train.shape[1])
)

X_train_selected = selector.fit_transform(
    X_train, y_train
)

X_test_selected = selector.transform(X_test)

selected_genes = gene_names[selector.get_support()]

print("Selected genes:", len(selected_genes))

# Compare against previously saved feature list
saved_features_path = RESULTS / "FCIBC02_selected_features.csv"

if saved_features_path.exists():
    saved_features = pd.read_csv(saved_features_path)["gene"].astype(str).tolist()

    if saved_features == selected_genes.tolist():
        print("Feature selection matches the original saved list.")
    else:
        print("WARNING: Recomputed feature list differs from saved list.")

# --------------------------------------------------
# TRAIN RANDOM FOREST
# --------------------------------------------------

print("\nTraining Random Forest...")

model = RandomForestClassifier(
    n_estimators=200,
    max_depth=12,
    min_samples_leaf=3,
    class_weight="balanced",
    random_state=RANDOM_STATE,
    n_jobs=-1
)

model.fit(X_train_selected, y_train)

print("Random Forest training completed.")

print(
    "Test accuracy:",
    round(model.score(X_test_selected, y_test), 4)
)

# --------------------------------------------------
# PREPARE SHAP DATA
# --------------------------------------------------

print("\nPreparing SHAP background and explanation samples...")

rng = np.random.default_rng(RANDOM_STATE)

background_n = min(N_BACKGROUND, X_train_selected.shape[0])
explain_n = min(N_EXPLAIN, X_test_selected.shape[0])

background_indices = rng.choice(
    X_train_selected.shape[0],
    size=background_n,
    replace=False
)

explain_indices = rng.choice(
    X_test_selected.shape[0],
    size=explain_n,
    replace=False
)

background = X_train_selected[
    background_indices
]

X_explain = X_test_selected[
    explain_indices
]

y_explain = y_test[explain_indices]

# Convert only these small selected matrices to dense
if sparse.issparse(background):
    background = background.toarray()

if sparse.issparse(X_explain):
    X_explain = X_explain.toarray()

background_df = pd.DataFrame(
    background,
    columns=selected_genes
)

explain_df = pd.DataFrame(
    X_explain,
    columns=selected_genes
)

# --------------------------------------------------
# SHAP EXPLANATION
# --------------------------------------------------

print("\nCalculating SHAP values...")

explainer = shap.TreeExplainer(
    model,
    data=background_df,
    feature_perturbation="interventional",
    model_output="probability"
)

shap_values = explainer(
    explain_df,
    check_additivity=False
)

values = shap_values.values

# Handle SHAP versions that return a separate output
# dimension for each class.
if isinstance(values, list):
    values = values[1]

elif values.ndim == 3:
    values = values[:, :, 1]

print("SHAP matrix shape:", values.shape)

# --------------------------------------------------
# SAVE GENE-LEVEL SHAP RANKING
# --------------------------------------------------

print("\nRanking genes by mean absolute SHAP...")

mean_abs_shap = np.abs(values).mean(axis=0)
mean_shap = values.mean(axis=0)

shap_ranking = pd.DataFrame({
    "Gene": selected_genes,
    "Mean_Absolute_SHAP": mean_abs_shap,
    "Mean_SHAP": mean_shap
})

shap_ranking = shap_ranking.sort_values(
    "Mean_Absolute_SHAP",
    ascending=False
)

shap_ranking.to_csv(
    OUT / "FCIBC02_SHAP_gene_ranking.csv",
    index=False
)

print("\nTop 20 SHAP genes:")
print(shap_ranking.head(20).to_string(index=False))

# --------------------------------------------------
# SAVE CELL-LEVEL SHAP VALUES
# --------------------------------------------------

shap_cell_df = pd.DataFrame(
    values,
    columns=selected_genes
)

shap_cell_df.insert(
    0,
    "True_Label",
    y_explain
)

shap_cell_df.to_csv(
    OUT / "FCIBC02_SHAP_cell_values.csv",
    index=False
)

# --------------------------------------------------
# SHAP SUMMARY PLOT
# --------------------------------------------------

print("\nCreating SHAP summary plot...")

plt.figure()

shap.summary_plot(
    values,
    explain_df,
    show=False,
    max_display=25
)

plt.tight_layout()

plt.savefig(
    OUT / "FCIBC02_SHAP_summary.png",
    dpi=300,
    bbox_inches="tight"
)

plt.close()

# --------------------------------------------------
# SHAP BAR PLOT
# --------------------------------------------------

print("Creating SHAP bar plot...")

plt.figure()

shap.summary_plot(
    values,
    explain_df,
    plot_type="bar",
    show=False,
    max_display=25
)

plt.tight_layout()

plt.savefig(
    OUT / "FCIBC02_SHAP_bar.png",
    dpi=300,
    bbox_inches="tight"
)

plt.close()

# --------------------------------------------------
# KINASE-FOCUSED ANALYSIS
# --------------------------------------------------

print("\nExtracting kinase candidates...")

kinase_genes = [
    "LYN", "CDK4", "CDK6", "MAP3K8", "PLK2",
    "PRKDC", "EGFR", "WEE1", "CSNK2A2",
    "DAPK1", "INSR", "IGF1R", "RAF1",
    "AKT2", "CDK7", "AURKB", "RPS6KB2",
    "DUSP1", "DUSP4", "MAPKAP1",
    "PPP1CA", "PPP2R1A", "CDKN2A", "CDKN2B"
]

kinase_results = shap_ranking[
    shap_ranking["Gene"].isin(kinase_genes)
].copy()

kinase_results.to_csv(
    OUT / "FCIBC02_SHAP_kinase_candidates.csv",
    index=False
)

print("\nKinase candidate SHAP ranking:")

if len(kinase_results):
    print(kinase_results.to_string(index=False))
else:
    print("No listed candidates were present among the selected 500 genes.")

# --------------------------------------------------
# SAVE SUMMARY
# --------------------------------------------------

summary = pd.DataFrame({
    "Metric": [
        "Total cells",
        "Training cells",
        "Testing cells",
        "Selected genes",
        "SHAP-explained cells",
        "SHAP background cells",
        "Random Forest test accuracy"
    ],
    "Value": [
        len(y),
        len(y_train),
        len(y_test),
        len(selected_genes),
        len(y_explain),
        len(background),
        model.score(X_test_selected, y_test)
    ]
})

summary.to_csv(
    OUT / "FCIBC02_SHAP_analysis_summary.csv",
    index=False
)

print("\n" + "=" * 60)
print("SHAP ANALYSIS COMPLETED")
print("=" * 60)

print("\nOutput directory:")
print(OUT)

print("\nGenerated files:")
for file in sorted(OUT.iterdir()):
    print("-", file.name)
