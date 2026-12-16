
import pandas as pd
from pathlib import Path

conditions = [
    ("Pre", 602, "Pretreatment"),
    ("DMSO", 459, "Vehicle control"),
    ("Tax", 752, "Paclitaxel"),
    ("JQ1-A", 697, "JQ1-related sample; verify finer annotation"),
    ("JQ1-B", 868, "JQ1-related sample; verify finer annotation"),
    ("JQ1+Tax", 643, "JQ1 + paclitaxel"),
    ("Pal", 693, "Palbociclib"),
    ("JQ1+Pal", 1024, "JQ1 + palbociclib"),
]

geo_accessions = {
    "Pre": "GSM3833409",
    "DMSO": "GSM3833410",
    "Tax": "GSM3833411",
    "JQ1-A": "GSM3833412",
    "JQ1+Tax": "GSM3833413",
    "Pal": "GSM3833414",
    "JQ1-B": "GSM3833415",
    "JQ1+Pal": "GSM3833416",
}

df = pd.DataFrame(
    conditions,
    columns=["orig.ident", "cell_count", "condition_description"]
)

df["GEO_sample"] = df["orig.ident"].map(geo_accessions)
df["cell_line"] = "SUM159"
df["resistance_status"] = "Not established from condition name alone"

Path("results").mkdir(exist_ok=True)
out = "results/GSE131984_source_annotation_audit.csv"
df.to_csv(out, index=False)

print(df.to_string(index=False))
print("\nTotal cells:", df["cell_count"].sum())
print("Saved:", out)
