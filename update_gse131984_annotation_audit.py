
import pandas as pd
from pathlib import Path

rows = [
    ["Pre", 602, "GSM3833409", "Pretreatment", "Verify from source"],
    ["DMSO", 459, "GSM3833410", "Vehicle control", "Verify from source"],
    ["Tax", 752, "GSM3833411", "Paclitaxel", "Drug exposure; resistance not established"],
    ["JQ1-A", 697, "GSM3833412", "JQ1 + paclitaxel (description)", "Conflict: treatment field says JQ1"],
    ["JQ1-B", 868, "GSM3833415", "JQ1 + palbociclib (description)", "Conflict: treatment field says JQ1"],
    ["JQ1+Tax", 643, "GSM3833413", "JQ1 + paclitaxel", "Resistance not established from name alone"],
    ["Pal", 693, "GSM3833414", "Palbociclib", "Drug exposure; resistance not established"],
    ["JQ1+Pal", 1024, "GSM3833416", "JQ1 + palbociclib", "Resistance not established from name alone"],
]

columns = [
    "orig.ident", "original_cell_count", "GEO_sample",
    "description_interpretation", "annotation_note"
]

df = pd.DataFrame(rows, columns=columns)
out = Path("results/GSE131984_annotation_audit_reviewed.csv")
out.parent.mkdir(parents=True, exist_ok=True)
df.to_csv(out, index=False)

print(df.to_string(index=False))
print("\nSaved:", out)
print("\nNote: these are annotation findings, not confirmed resistance labels.")
