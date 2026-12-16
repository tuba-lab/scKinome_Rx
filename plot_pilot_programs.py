
from pathlib import Path

import pandas as pd
import matplotlib.pyplot as plt

# Project paths
PROJECT_DIR = Path.cwd()
INPUT_FILE = (
    PROJECT_DIR
    / "results"
    / "GSE163836_pilot_program_scores.csv"
)

RESULTS_DIR = PROJECT_DIR / "results"
PLOTS_DIR = RESULTS_DIR / "pilot_program_plots"
PLOTS_DIR.mkdir(parents=True, exist_ok=True)

# Load scores
print("Loading pilot gene-program scores...")
df = pd.read_csv(INPUT_FILE)

print("Loaded cells:", len(df))
print("Available columns:", list(df.columns))

# Compare only the matched parental and resistant populations
group_column = "group"

required_groups = ["FCIBC02", "FCIBC02PR"]

available_groups = df[group_column].dropna().unique().tolist()

for group in required_groups:
    if group not in available_groups:
        raise ValueError(
            f"Group '{group}' was not found. "
            f"Available groups: {available_groups}"
        )

comparison = df[
    df[group_column].isin(required_groups)
].copy()

# Ensure consistent order in every plot
comparison[group_column] = pd.Categorical(
    comparison[group_column],
    categories=required_groups,
    ordered=True
)

programs = {
    "score_PI3K_AKT_mTOR": "PI3K-AKT-mTOR",
    "score_MAPK_signalling": "MAPK signalling",
    "score_Cell_cycle": "Cell cycle",
    "score_Apoptosis": "Apoptosis"
}

# Save descriptive statistics for the two groups
summary = (
    comparison
    .groupby(group_column, observed=True)[list(programs)]
    .agg(["mean", "median", "std", "count"])
)

summary.to_csv(
    RESULTS_DIR / "GSE163836_parental_resistant_score_stats.csv"
)

# Create one violin plot for each program
for column, title in programs.items():

    parental = comparison.loc[
        comparison[group_column] == "FCIBC02", column
    ].dropna()

    resistant = comparison.loc[
        comparison[group_column] == "FCIBC02PR", column
    ].dropna()

    fig, ax = plt.subplots(figsize=(7, 5))

    violin = ax.violinplot(
        [parental, resistant],
        positions=[1, 2],
        showmeans=True,
        showmedians=True,
        showextrema=True
    )

    ax.set_xticks([1, 2])
    ax.set_xticklabels(["FCIBC02 (parental)", "FCIBC02PR (resistant)"])
    ax.set_ylabel("Gene-program score")
    ax.set_title(title + "\nExploratory comparison")
    ax.axhline(0, linestyle="--", linewidth=1)
    ax.grid(axis="y", alpha=0.25)

    fig.tight_layout()

    output_file = PLOTS_DIR / f"{column}_violin.png"
    fig.savefig(output_file, dpi=300, bbox_inches="tight")
    plt.close(fig)

    print("Saved plot:", output_file)

print("\nAll four violin plots have been generated.")
print("Plot folder:", PLOTS_DIR)
print(
    "Statistics file:",
    RESULTS_DIR / "GSE163836_parental_resistant_score_stats.csv"
)
print(
    "\nImportant: cells are not independent biological replicates. "
    "These plots are descriptive, not confirmatory statistical tests."
)
