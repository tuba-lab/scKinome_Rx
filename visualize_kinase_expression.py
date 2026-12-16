
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from pathlib import Path

# ==========================================
# 1. LOAD EXPRESSION RESULTS
# ==========================================

input_file = "results/FCIBC02_kinase_expression_comparison.csv"

output_dir = Path("results/kinase_visualizations")
output_dir.mkdir(parents=True, exist_ok=True)

df = pd.read_csv(input_file)

print("Genes loaded:", len(df))
print(df.head())

# ==========================================
# 2. FIGURE 1: EXPRESSION HEATMAP
# ==========================================

heatmap_data = df.set_index("Gene")[
    ["Parental_mean", "Resistant_mean"]
]

plt.figure(figsize=(8, 11))

sns.heatmap(
    heatmap_data,
    annot=True,
    fmt=".3f",
    cmap="RdYlBu_r",
    linewidths=0.5,
    cbar_kws={"label": "Mean normalized expression"}
)

plt.title(
    "Kinase-Associated Gene Expression\nParental vs Paclitaxel-Resistant Cells",
    fontsize=13
)

plt.xlabel("Cell group")
plt.ylabel("Candidate genes")
plt.tight_layout()

plt.savefig(
    output_dir / "01_kinase_expression_heatmap.png",
    dpi=300,
    bbox_inches="tight"
)

plt.close()

# ==========================================
# 3. FIGURE 2: MEAN EXPRESSION DIFFERENCE
# ==========================================

df_sorted = df.sort_values(
    "Mean_difference_resistant_minus_parental"
)

plt.figure(figsize=(10, 8))

plt.barh(
    df_sorted["Gene"],
    df_sorted["Mean_difference_resistant_minus_parental"]
)

plt.axvline(0, linestyle="--", linewidth=1)

plt.title(
    "Expression Difference: Resistant minus Parental",
    fontsize=13
)

plt.xlabel("Difference in mean normalized expression")
plt.ylabel("Gene")

plt.tight_layout()

plt.savefig(
    output_dir / "02_kinase_expression_difference.png",
    dpi=300,
    bbox_inches="tight"
)

plt.close()

# ==========================================
# 4. FIGURE 3: PERCENTAGE OF EXPRESSING CELLS
# ==========================================

dot_data = df.melt(
    id_vars="Gene",
    value_vars=[
        "Parental_expressing_cells_pct",
        "Resistant_expressing_cells_pct"
    ],
    var_name="Group",
    value_name="Expressing_cells_percentage"
)

dot_data["Group"] = dot_data["Group"].replace({
    "Parental_expressing_cells_pct": "Parental",
    "Resistant_expressing_cells_pct": "Resistant"
})

plt.figure(figsize=(10, 9))

sns.scatterplot(
    data=dot_data,
    x="Group",
    y="Gene",
    size="Expressing_cells_percentage",
    hue="Expressing_cells_percentage",
    sizes=(30, 300),
    palette="viridis",
    legend="brief"
)

plt.title(
    "Percentage of Cells Expressing Kinase-Associated Genes",
    fontsize=13
)

plt.xlabel("Cell group")
plt.ylabel("Gene")

plt.tight_layout()

plt.savefig(
    output_dir / "03_kinase_expressing_cells_dotplot.png",
    dpi=300,
    bbox_inches="tight"
)

plt.close()

# ==========================================
# 5. SUMMARY
# ==========================================

print("\n========== VISUALIZATION COMPLETE ==========")

for file in sorted(output_dir.glob("*.png")):
    print("Saved:", file)

print("\nAll three figures generated successfully!")
