# -*- coding: utf-8 -*-
import pandas as pd
from pathlib import Path

rows = [
    {
        "Dataset": "GSE163836",
        "Drug": "Paclitaxel",
        "Cancer": "Breast cancer",
        "Evidence": "FCIBC02 parental vs resistant derivative",
        "Independent_replicates": "Not established",
        "Decision": "Exploratory only",
        "Reason": "No established independent biological replicates"
    },
    {
        "Dataset": "scDrugAtlas Paclitaxel",
        "Drug": "Paclitaxel",
        "Cancer": "Breast cancer",
        "Evidence": "Integrated single-cell response labels",
        "Independent_replicates": "Requires source audit",
        "Decision": "Conditional",
        "Reason": "Cell line and batch are confounded; verify source labels"
    },
    {
        "Dataset": "scDrugAtlas Palbociclib",
        "Drug": "Palbociclib",
        "Cancer": "Breast cancer",
        "Evidence": "693 treated and 1061 control cells",
        "Independent_replicates": "Requires source audit",
        "Decision": "Exploratory only",
        "Reason": "Treatment versus control does not establish resistance"
    },
    {
        "Dataset": "GSE131984",
        "Drug": "Multiple treatments",
        "Cancer": "Breast cancer cell line",
        "Evidence": "Original treatment-condition metadata",
        "Independent_replicates": "Triplicates reportedly pooled",
        "Decision": "Exploratory only",
        "Reason": "Resistance labels unconfirmed; two annotations conflict"
    },
    {
        "Dataset": "GSE164458",
        "Drug": "Paclitaxel-containing regimens",
        "Cancer": "Triple-negative breast cancer",
        "Evidence": "482 pretreatment patient profiles with response",
        "Independent_replicates": "482 patient profiles; verify independence",
        "Decision": "Candidate external validation",
        "Reason": "Freeze signature first and account for treatment arm"
    },
    {
        "Dataset": "scCT-DB",
        "Drug": "Multiple treatments",
        "Cancer": "Multiple cancers",
        "Evidence": "Previously examined patient-derived datasets",
        "Independent_replicates": "Must be checked per cohort",
        "Decision": "Pending eligibility review",
        "Reason": "Confirm sample counts and response labels"
    }
]

out = Path("results/dataset_eligibility_table.csv")
pd.DataFrame(rows).to_csv(out, index=False, encoding="utf-8")

print("Created:", out)
print("Datasets recorded:", len(rows))
print("Status: PROVISIONAL; eligibility review is still required.")
