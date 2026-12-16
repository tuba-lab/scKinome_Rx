import pandas as pd
from pathlib import Path

results = Path("results")

candidates = pd.read_csv(results / "candidate_kinase_genes.csv")
discovery = pd.read_csv(results / "FCIBC02PR_vs_FCIBC02_all_genes.csv")
clinical = pd.read_csv(results / "scKinome_Rx_evidence_table.csv")

audit = candidates.rename(columns={"gene": "gene"}).merge(
    discovery[["names", "logfoldchanges", "pvals_adj"]],
    left_on="gene",
    right_on="names",
    how="left"
)

audit = audit.drop(columns=["names"])

audit = audit.merge(
    clinical[["gene", "odds_ratio_per_expression_unit",
              "p_value", "adjusted_p_value",
              "clinical_FDR_significant"]],
    on="gene",
    how="left"
)

audit["discovery_direction"] = audit["logfoldchanges"].apply(
    lambda x: "Increased in resistant derivative"
    if pd.notna(x) and x > 0
    else ("Decreased in resistant derivative"
          if pd.notna(x) and x < 0 else "No change or unavailable")
)

audit["clinical_status"] = audit["adjusted_p_value"].apply(
    lambda x: "Not yet assessed"
    if pd.isna(x)
    else ("FDR significant" if x < 0.05 else "Not FDR significant")
)

audit.to_csv(results / "scKinome_Rx_58_gene_audit.csv", index=False)

print("Saved: results/scKinome_Rx_58_gene_audit.csv")
print("Total candidates:", len(audit))
print("\nClinical assessment coverage:")
print(audit["clinical_status"].value_counts(dropna=False))
print("\nTop discovery candidates:")
print(
    audit.sort_values("pvals_adj")[
        ["gene", "logfoldchanges", "pvals_adj", "clinical_status"]
    ].head(15).to_string(index=False)
)
