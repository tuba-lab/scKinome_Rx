
from pathlib import Path
import pandas as pd
import numpy as np

# ============================================================
# INTEGRATED KINASE CANDIDATE ANALYSIS
# Differential Expression + ML + GSEA
# ============================================================

ROOT = Path.cwd()
RESULTS = ROOT / "results"

DE_FILE = RESULTS / "FCIBC02_differential_expression.csv"
ML_FILE = RESULTS / "FCIBC02_combined_gene_ranking.csv"
GSEA_FILE = RESULTS / "GSEA_FCIBC02" / "FCIBC02_GSEA_SIGNIFICANT.csv"

OUT_DIR = RESULTS / "Integrated_Kinase_Analysis"
OUT_DIR.mkdir(parents=True, exist_ok=True)


# ============================================================
# 1. CURATED KINASE PANEL
# This is a focused candidate panel, NOT the complete human
# kinome. Family assignments are broad classifications.
# ============================================================

kinase_families = {
    # AGC family
    "AKT1": "AGC - AKT",
    "AKT2": "AGC - AKT",
    "AKT3": "AGC - AKT",
    "PRKAA1": "AGC - AMPK",
    "PRKAA2": "AGC - AMPK",
    "PRKACA": "AGC - PKA",
    "PRKACB": "AGC - PKA",
    "PRKCA": "AGC - PKC",
    "PRKCB": "AGC - PKC",
    "PRKCD": "AGC - PKC",
    "PRKCE": "AGC - PKC",
    "RPS6KA1": "AGC - RSK",
    "RPS6KA2": "AGC - RSK",
    "RPS6KB1": "AGC - S6K",
    "RPS6KB2": "AGC - S6K",

    # CAMK family
    "CAMK2A": "CAMK",
    "CAMK2B": "CAMK",
    "CAMK2D": "CAMK",
    "CAMK2G": "CAMK",
    "CAMK4": "CAMK",
    "DAPK1": "CAMK",
    "DAPK2": "CAMK",
    "PDPK1": "AGC/CAMK-related",

    # CMGC family
    "CDK1": "CMGC - CDK",
    "CDK2": "CMGC - CDK",
    "CDK4": "CMGC - CDK",
    "CDK5": "CMGC - CDK",
    "CDK6": "CMGC - CDK",
    "CDK7": "CMGC - CDK",
    "CDK9": "CMGC - CDK",
    "GSK3A": "CMGC - GSK",
    "GSK3B": "CMGC - GSK",
    "MAPK1": "CMGC - MAPK/ERK",
    "MAPK3": "CMGC - MAPK/ERK",
    "MAPK8": "CMGC - MAPK/JNK",
    "MAPK9": "CMGC - MAPK/JNK",
    "MAPK14": "CMGC - MAPK/p38",
    "MAP2K1": "CMGC - MAP2K/MEK",
    "MAP2K2": "CMGC - MAP2K/MEK",
    "MAP2K3": "CMGC - MAP2K",
    "MAP2K4": "CMGC - MAP2K",
    "MAP2K6": "CMGC - MAP2K",
    "MAP2K7": "CMGC - MAP2K",

    # TK family
    "ABL1": "TK - ABL",
    "EGFR": "TK - EGFR",
    "ERBB2": "TK - EGFR",
    "ERBB3": "TK - EGFR",
    "ERBB4": "TK - EGFR",
    "FGFR1": "TK - FGFR",
    "FGFR2": "TK - FGFR",
    "FGFR3": "TK - FGFR",
    "FGFR4": "TK - FGFR",
    "INSR": "TK - Insulin receptor",
    "IGF1R": "TK - Insulin receptor",
    "KIT": "TK - PDGFR",
    "KDR": "TK - VEGFR",
    "LYN": "TK - Src family",
    "SRC": "TK - Src family",
    "FYN": "TK - Src family",
    "YES1": "TK - Src family",
    "JAK1": "TK - JAK",
    "JAK2": "TK - JAK",
    "JAK3": "TK - JAK",
    "TYK2": "TK - JAK",
    "MET": "TK - MET",
    "PDGFRA": "TK - PDGFR",
    "PDGFRB": "TK - PDGFR",

    # STE family
    "RAF1": "STE - RAF",
    "BRAF": "STE - RAF",
    "ARAF": "STE - RAF",
    "MAP3K1": "STE - MAP3K",
    "MAP3K7": "STE - MAP3K",
    "MAP3K8": "STE - MAP3K",
    "MAP3K11": "STE - MAP3K",
    "MAP4K2": "STE - MAP4K",
    "MAP4K4": "STE - MAP4K",
    "PAK1": "STE - PAK",
    "PAK2": "STE - PAK",
    "PAK4": "STE - PAK",
    "TAOK1": "STE - TAO",
    "TAOK2": "STE - TAO",

    # Other kinase groups
    "AURKA": "Other - Aurora",
    "AURKB": "Other - Aurora",
    "PLK1": "Other - Polo-like",
    "PLK2": "Other - Polo-like",
    "PLK3": "Other - Polo-like",
    "WEE1": "Other - WEE",
    "CHEK1": "Other - Checkpoint",
    "CHEK2": "Other - Checkpoint",
    "ATM": "Other - PIKK",
    "ATR": "Other - PIKK",
    "PRKDC": "Other - PIKK",
    "MTOR": "Other - PIKK",
    "STK11": "Other - STE20-related",
    "STK3": "Other - STE20-related",
    "STK4": "Other - STE20-related",
    "TBK1": "Other - IKK-related",
    "IKBKB": "Other - IKK-related",
    "CSNK1A1": "Other - CK1",
    "CSNK2A1": "Other - CK2",
    "CSNK2A2": "Other - CK2",
    "CSNK2B": "Other - CK2",
    "MKNK1": "Other - MKNK",
    "MKNK2": "Other - MKNK",
}

# These are not protein kinases. Keep them separate.
kinase_regulators = {
    "CDKN1A": "CDK inhibitor",
    "CDKN1B": "CDK inhibitor",
    "CDKN2A": "CDK inhibitor",
    "CDKN2B": "CDK inhibitor",
    "CDKN2C": "CDK inhibitor",
    "CDKN2D": "CDK inhibitor",
    "CCND1": "Cyclin regulator",
    "CCND3": "Cyclin regulator",
    "CCNE1": "Cyclin regulator",
    "CCNE2": "Cyclin regulator",
    "CCNA2": "Cyclin regulator",
    "DUSP1": "Dual-specificity phosphatase",
    "DUSP2": "Dual-specificity phosphatase",
    "DUSP4": "Dual-specificity phosphatase",
    "DUSP5": "Dual-specificity phosphatase",
    "DUSP6": "Dual-specificity phosphatase",
    "DUSP7": "Dual-specificity phosphatase",
    "DUSP9": "Dual-specificity phosphatase",
    "PTPN1": "Protein tyrosine phosphatase",
    "PTPN6": "Protein tyrosine phosphatase",
    "PTPN11": "Protein tyrosine phosphatase",
    "PPP2CA": "Protein phosphatase",
    "PPP2CB": "Protein phosphatase",
    "PPP2R1A": "Phosphatase regulatory subunit",
    "PPP2R1B": "Phosphatase regulatory subunit",
    "PPP1CA": "Protein phosphatase",
    "PPP1CB": "Protein phosphatase",
    "MAPKAP1": "mTOR signalling scaffold",
    "AKT1S1": "AKT/mTOR pathway regulator",
}


# ============================================================
# 2. HELPER FUNCTIONS
# ============================================================

def find_gene_column(df):
    candidates = [
        "Gene", "gene", "gene_symbol",
        "Gene Symbol", "genes", "Unnamed: 0"
    ]

    for col in candidates:
        if col in df.columns:
            return col

    raise ValueError(
        f"Could not identify gene column. Columns: {list(df.columns)}"
    )


def find_column(df, candidates):
    for col in candidates:
        if col in df.columns:
            return col
    return None


def clean_gene_names(series):
    return (
        series.astype(str)
        .str.strip()
        .str.upper()
    )


# ============================================================
# 3. LOAD DIFFERENTIAL EXPRESSION RESULTS
# ============================================================

print("\n[1/5] Loading differential expression results...")

if not DE_FILE.exists():
    raise FileNotFoundError(DE_FILE)

de = pd.read_csv(DE_FILE)

gene_col = find_gene_column(de)
de = de.rename(columns={gene_col: "Gene"})
de["Gene"] = clean_gene_names(de["Gene"])

# Standardise likely column names
rename_map = {}

for col in de.columns:
    low = col.lower().replace(" ", "").replace("_", "")

    if low in ["log2fc", "logfoldchange", "logfc"]:
        rename_map[col] = "Log2FC"
    elif low in ["fdr", "padj", "adjustedpvalue", "adjpval"]:
        rename_map[col] = "FDR"
    elif low in ["pvalue", "pval"]:
        rename_map[col] = "P_value"
    elif low in ["teststatistic", "statistic"]:
        rename_map[col] = "Test_statistic"

de = de.rename(columns=rename_map)

for col in ["Log2FC", "FDR", "P_value", "Test_statistic"]:
    if col in de.columns:
        de[col] = pd.to_numeric(de[col], errors="coerce")

de = de.drop_duplicates("Gene")

print("DE genes loaded:", len(de))


# ============================================================
# 4. LOAD ML FEATURE IMPORTANCE
# ============================================================

print("\n[2/5] Loading ML feature ranking...")

if ML_FILE.exists():

    ml = pd.read_csv(ML_FILE)

    ml_gene_col = find_gene_column(ml)
    ml = ml.rename(columns={ml_gene_col: "Gene"})
    ml["Gene"] = clean_gene_names(ml["Gene"])

    # Identify numeric importance-related columns
    importance_cols = []

    for col in ml.columns:
        if col == "Gene":
            continue

        name = col.lower()

        if any(term in name for term in [
            "importance", "score", "rank",
            "logistic", "randomforest",
            "linearsvc", "combined"
        ]):
            if pd.api.types.is_numeric_dtype(ml[col]):
                importance_cols.append(col)

    # Fallback: use available numeric columns if no named importance
    if not importance_cols:
        importance_cols = [
            col for col in ml.select_dtypes(include=np.number).columns
            if col not in ["index"]
        ]

    for col in importance_cols:
        ml[col] = pd.to_numeric(ml[col], errors="coerce")

    if importance_cols:
        ml["ML_Importance"] = ml[importance_cols].mean(axis=1)
        ml = ml[["Gene", "ML_Importance"] + importance_cols]
    else:
        ml = ml[["Gene"]]
        ml["ML_Importance"] = np.nan

    ml = ml.drop_duplicates("Gene")

    print("ML genes loaded:", len(ml))
    print("ML importance columns:", importance_cols)

else:
    print("ML ranking file not found:", ML_FILE)
    print("Continuing with DE and kinase annotation.")
    ml = pd.DataFrame(columns=["Gene", "ML_Importance"])


# ============================================================
# 5. MERGE DE AND ML
# ============================================================

print("\n[3/5] Integrating DE and ML results...")

integrated = de.merge(
    ml,
    on="Gene",
    how="left"
)

integrated["Kinase_Family"] = integrated["Gene"].map(
    kinase_families
)

integrated["Regulator_Type"] = integrated["Gene"].map(
    kinase_regulators
)

integrated["Candidate_Class"] = np.select(
    [
        integrated["Kinase_Family"].notna(),
        integrated["Regulator_Type"].notna()
    ],
    [
        "Protein kinase",
        "Kinase pathway regulator"
    ],
    default="Other"
)

# Flag statistically significant DE genes
if "FDR" in integrated.columns:
    integrated["DE_Significant"] = (
        (integrated["FDR"] < 0.05) &
        (integrated["Log2FC"].abs() > 0.25)
    )
else:
    integrated["DE_Significant"] = False

# Rank by ML importance where available
integrated["ML_Rank"] = (
    integrated["ML_Importance"]
    .rank(ascending=False, method="min")
)

# Retain actual kinases and kinase-related regulators
candidates = integrated[
    integrated["Candidate_Class"].isin([
        "Protein kinase",
        "Kinase pathway regulator"
    ])
].copy()

# Prioritise genes with DE significance and ML contribution
candidates["Priority_Score"] = (
    candidates["DE_Significant"].astype(int) * 2 +
    candidates["ML_Importance"].fillna(0)
)

candidates = candidates.sort_values(
    ["DE_Significant", "ML_Importance"],
    ascending=[False, False]
)

candidates.to_csv(
    OUT_DIR / "FCIBC02_integrated_kinase_candidates.csv",
    index=False
)


# ============================================================
# 6. ADD SIGNIFICANT GSEA LEADING-EDGE EVIDENCE
# ============================================================

print("\n[4/5] Checking significant GSEA leading-edge genes...")

candidates["GSEA_Pathways"] = ""

if GSEA_FILE.exists():

    gsea = pd.read_csv(GSEA_FILE)

    term_col = find_column(gsea, ["Term", "term"])
    lead_col = find_column(
        gsea,
        ["Lead_genes", "Lead genes", "lead_genes"]
    )

    if term_col and lead_col:

        pathway_map = {}

        for _, row in gsea.iterrows():

            term = str(row[term_col])
            genes = str(row[lead_col])

            for gene in genes.split(";"):

                gene = gene.strip().upper()

                if gene and gene.lower() != "nan":
                    pathway_map.setdefault(gene, []).append(term)

        candidates["GSEA_Pathways"] = candidates["Gene"].map(
            lambda gene: "; ".join(
                pathway_map.get(gene, [])
            )
        )

        candidates["In_GSEA_Leading_Edge"] = (
            candidates["GSEA_Pathways"] != ""
        )

    else:
        print("Could not identify GSEA term/leading-edge columns.")
        candidates["In_GSEA_Leading_Edge"] = False

else:
    print("Significant GSEA file not found:", GSEA_FILE)
    candidates["In_GSEA_Leading_Edge"] = False


# Save updated integrated candidate table
candidates.to_csv(
    OUT_DIR / "FCIBC02_integrated_kinase_candidates.csv",
    index=False
)


# ============================================================
# 7. CREATE PRIORITY AND SUMMARY TABLES
# ============================================================

print("\n[5/5] Creating final reports...")

# Actual kinases only
actual_kinases = candidates[
    candidates["Candidate_Class"] == "Protein kinase"
].copy()

actual_kinases.to_csv(
    OUT_DIR / "FCIBC02_actual_kinases.csv",
    index=False
)

# Kinase pathway regulators
regulators = candidates[
    candidates["Candidate_Class"] == "Kinase pathway regulator"
].copy()

regulators.to_csv(
    OUT_DIR / "FCIBC02_kinase_regulators.csv",
    index=False
)

# Strongest candidate shortlist:
# prioritise DE significance, ML importance and GSEA overlap.
priority = candidates.sort_values(
    [
        "DE_Significant",
        "In_GSEA_Leading_Edge",
        "ML_Importance"
    ],
    ascending=[False, False, False]
)

priority.head(30).to_csv(
    OUT_DIR / "FCIBC02_top_30_kinase_candidates.csv",
    index=False
)

# Summary counts
summary = pd.DataFrame({
    "Metric": [
        "Total DE genes",
        "Protein kinase candidates",
        "Kinase pathway regulators",
        "DE-significant kinase candidates",
        "Kinase candidates with ML importance",
        "Kinase candidates in significant GSEA leading edges"
    ],
    "Value": [
        len(de),
        len(actual_kinases),
        len(regulators),
        int(actual_kinases["DE_Significant"].sum()),
        int(actual_kinases["ML_Importance"].notna().sum()),
        int(actual_kinases["In_GSEA_Leading_Edge"].sum())
    ]
})

summary.to_csv(
    OUT_DIR / "FCIBC02_kinase_analysis_summary.csv",
    index=False
)

print("\n" + "=" * 65)
print("INTEGRATED KINASE ANALYSIS COMPLETED")
print("=" * 65)

print("\nSUMMARY:")
print(summary.to_string(index=False))

print("\nTOP 20 CANDIDATES:")

display_cols = [
    "Gene",
    "Candidate_Class",
    "Kinase_Family",
    "Regulator_Type",
    "Log2FC",
    "FDR",
    "ML_Importance",
    "DE_Significant",
    "In_GSEA_Leading_Edge"
]

display_cols = [
    c for c in display_cols
    if c in priority.columns
]

print(
    priority[display_cols]
    .head(20)
    .to_string(index=False)
)

print("\nSaved files in:")
print(OUT_DIR)

for file in sorted(OUT_DIR.glob("*.csv")):
    print("-", file.name)
