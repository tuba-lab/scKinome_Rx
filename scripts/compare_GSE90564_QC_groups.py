
import pandas as pd

df = pd.read_csv("results/GSE90564_all_samples_QC.csv")

# Identify cell line and sample group from filenames
def get_cell_line(sample):
    s = sample.upper()

    if "BT20" in s:
        return "BT20"
    elif "SUM149" in s:
        return "SUM149"
    elif "MDA-231" in s or "MDA-MB-231" in s:
        return "MDA-MB-231"
    elif "MDA-436" in s or "MDA-MB-436" in s:
        return "MDA-MB-436"
    elif "MDA-468" in s or "MDA-MB-468" in s:
        return "MDA-MB-468"

    return "Unknown"


def get_group(sample):
    s = sample.upper()

    if "_P" in s:
        return "Parental"
    elif "_R" in s:
        return "Resistant"

    return "Unknown"


df["Cell_Line"] = df["Sample"].apply(get_cell_line)
df["Group"] = df["Sample"].apply(get_group)

qc_columns = [
    "gIsFeatPopnOL_Percent",
    "gIsBGPopnOL_Percent",
    "gIsWellAboveBG_Percent"
]

print("\nQC SUMMARY BY CELL LINE AND GROUP")
print("=" * 80)

summary = (
    df.groupby(["Cell_Line", "Group"])[qc_columns]
    .agg(["mean", "std", "min", "max"])
    .round(3)
)

print(summary.to_string())

print("\nSAMPLE COUNTS")
print("=" * 80)
print(df.groupby(["Cell_Line", "Group"]).size())

summary.to_csv("results/GSE90564_QC_group_summary.csv")

print("\nSaved: results/GSE90564_QC_group_summary.csv")
