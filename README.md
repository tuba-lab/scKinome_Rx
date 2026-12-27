# scKinome_Rx

## Project Overview

**scKinome_Rx** is a computational cancer research project investigating shared molecular signatures of anticancer drug resistance, with a particular focus on kinase-associated transcriptional programs.

The project integrates bulk RNA-sequencing, single-cell RNA-sequencing and clinical gene-expression datasets to explore resistance-associated biomarkers, gene-expression patterns and potential biological mechanisms.

## Research Objectives

- Identify candidate genes associated with anticancer drug resistance.
- Investigate kinase-associated transcriptional programs.
- Explore shared and drug-specific resistance signatures.
- Compare candidate gene-expression patterns across independent datasets.
- Investigate the clinical relevance of candidate biomarkers.
- Apply interpretable machine-learning approaches to explore resistance-associated patterns.

## Datasets

The project uses publicly available datasets, including:

| GEO accession / Source | Data type | Research application |
|---|---|---|
| GSE163836 | Single-cell RNA-seq | Explore parental and paclitaxel-resistant breast cancer cell populations |
| GSE163361 | Bulk RNA-seq (RPKM) | Compare parental and drug-resistant cell populations |
| GSE206242 | Bulk RNA-seq | Investigate paclitaxel resistance in SUM159 cells |
| GSE131984 | Single-cell RNA-seq | Examine treatment-associated expression patterns |
| scDrugAtlas | Single-cell drug-response database | Explore cellular heterogeneity and drug-response patterns |
| GSE164458 | Clinical gene-expression data | Investigate candidate signatures in a TNBC clinical cohort |

*Dataset processing, sample structure and experimental conditions are assessed separately before analysis.*

## Analysis Components

### 1. Data Processing and Quality Control
- Dataset inspection and metadata auditing.
- Gene identifier mapping using Ensembl.
- Expression matrix preparation.
- Sample correlation and PCA.
- Expression distribution and quality assessment.

### 2. Differential Gene Expression
- Bulk RNA-seq differential-expression analysis.
- Comparison of parental and resistant cell populations.
- Candidate gene-expression analysis.
- Cross-dataset directional comparisons.

### 3. Kinase-Associated Analysis
- Kinase candidate identification and prioritization.
- CDK4, CDK6 and related regulatory gene investigation.
- DUSP1 and DUSP4 expression analysis.
- Investigation of kinase-associated resistance mechanisms.

### 4. Single-Cell Analysis
- Cell-level expression profiling.
- Drug-response metadata investigation.
- Resistant and parental population comparisons.
- Exploration of cellular heterogeneity.

### 5. Pathway and Functional Analysis
- Gene Set Enrichment Analysis (GSEA).
- Pathway enrichment.
- Mitochondrial gene analysis.
- Investigation of cell-cycle and signalling-associated pathways.

### 6. Clinical and Machine-Learning Analysis
- Clinical candidate signature evaluation.
- Repeated cross-validation.
- Model calibration and stability assessment.
- Clinically adjusted modelling.
- Model interpretability and candidate prioritization.

## Candidate Gene Signature

An exploratory six-gene candidate panel has been defined:

| Gene | Biological category |
|---|---|
| CDK4 | Cyclin-dependent kinase |
| CDK6 | Cyclin-dependent kinase |
| DUSP1 | Dual-specificity phosphatase |
| DUSP4 | Dual-specificity phosphatase |
| JUN | Transcription factor |
| FOS | Transcription factor |

The panel is used for comparative expression analysis and hypothesis generation. These candidates should not be considered clinically validated resistance biomarkers.

## Technologies and Tools

- Python 3
- pandas and NumPy
- Scanpy and AnnData
- SciPy
- scikit-learn
- Matplotlib and Seaborn
- GSEA / pathway enrichment tools
- Git and GitHub
- VS Code

## Repository Structure

```text
scKinome_Rx/
│
├── scripts/
│   ├── Data inspection and preprocessing
│   ├── Differential expression analysis
│   ├── Kinase-associated analysis
│   ├── Single-cell analysis
│   ├── Clinical validation
│   └── Machine-learning workflows
│
├── data/       # Local datasets (not uploaded)
├── results/    # Generated outputs (not uploaded)
├── README.md
└── requirements.txt
```

## Important Research Limitations

- Some single-cell comparisons have only one identified source sample per condition. Individual cells must not be treated as independent biological replicates.
- Bulk RNA-seq datasets with limited biological replication require cautious interpretation.
- RPKM expression matrices must be analysed using methods appropriate for normalized continuous expression values rather than raw-count methods such as DESeq2.
- Differences between cell lines, experimental conditions and datasets may affect cross-dataset comparisons.
- Candidate signatures and machine-learning findings require independent validation.

## Data Availability

Raw and processed datasets are not included in this repository because of their size and source-specific distribution requirements.

Datasets can be accessed through the corresponding Gene Expression Omnibus (GEO) accessions and the scDrugAtlas database.

## Reproducibility

Analysis scripts are maintained in the `scripts/` directory.

Before running an analysis:
1. Obtain the required dataset.
2. Place it in the appropriate local data directory.
3. Configure the input and output paths.
4. Install the required Python packages.
5. Follow the relevant script's instructions.

## Research Supervision

**Department of Life Sciences**  
Jamia Millia Islamia  
New Delhi, India

Research focus: Computational Biology, Bioinformatics, Cancer Drug Resistance and AI-driven Drug Discovery.
