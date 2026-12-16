
library(limma)

cat("limma version:", as.character(packageVersion("limma")), "\n")

# ============================================================
# 1. FILE PATHS AND OUTPUT FOLDERS
# ============================================================

expression_file <- "data/GSE86839_series_matrix.txt.gz"

annotation_file <- "data/GPL16686_Gemma_annotation.tsv.txt"

output_dir <- "results/GSE86839_limma"

dir.create(
  "results",
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# ============================================================
# 2. LOAD GEO EXPRESSION DATA
# ============================================================

cat("\nLoading GSE86839 expression data...\n")

con <- gzfile(expression_file, open = "rt")

lines <- readLines(con)

close(con)

start_line <- which(lines == "!series_matrix_table_begin")

end_line <- which(lines == "!series_matrix_table_end")

if (length(start_line) != 1 || length(end_line) != 1) {
  stop("Could not identify expression table boundaries.")
}

expression_data <- read.delim(
  textConnection(lines[(start_line + 1):(end_line - 1)]),
  header = TRUE,
  sep = "\t",
  quote = "\"",
  check.names = FALSE,
  stringsAsFactors = FALSE
)

if (!"ID_REF" %in% colnames(expression_data)) {
  stop("ID_REF column not found.")
}

probe_ids <- trimws(as.character(expression_data$ID_REF))

expression_matrix <- as.matrix(
  expression_data[, -1, drop = FALSE]
)

rownames(expression_matrix) <- probe_ids

storage.mode(expression_matrix) <- "numeric"

if (anyDuplicated(rownames(expression_matrix))) {
  stop("Duplicate probe IDs found.")
}

cat("\nExpression matrix loaded successfully!\n")

cat("Number of probes:", nrow(expression_matrix), "\n")

cat("Number of samples:", ncol(expression_matrix), "\n")

cat("\nSample names:\n")

print(colnames(expression_matrix))

# Check expected GEO sample accessions and their order.

expected_samples <- c(
  "GSM2309234",
  "GSM2309235",
  "GSM2309236",
  "GSM2309237",
  "GSM2309238",
  "GSM2309239",
  "GSM2309240",
  "GSM2309241"
)

if (!identical(colnames(expression_matrix), expected_samples)) {
  stop(
    "Sample IDs or sample order differ from the expected GEO order. ",
    "Check the sample metadata before continuing."
  )
}

# ============================================================
# 3. LOAD GPL16686 ANNOTATION
# ============================================================

cat("\nLoading GPL16686 annotation...\n")

annotation <- read.delim(
  annotation_file,
  header = TRUE,
  sep = "\t",
  comment.char = "#",
  check.names = FALSE,
  stringsAsFactors = FALSE
)

required_columns <- c(
  "ElementName",
  "GeneSymbols",
  "GeneNames"
)

if (!all(required_columns %in% colnames(annotation))) {
  stop("Required annotation columns are missing.")
}

annotation$ElementName <- trimws(
  as.character(annotation$ElementName)
)

annotation$GeneSymbols <- as.character(
  annotation$GeneSymbols
)

annotation$GeneNames <- as.character(
  annotation$GeneNames
)

# Match annotation IDs to expression probe IDs.

annotation_index <- match(
  rownames(expression_matrix),
  annotation$ElementName
)

matched_annotation <- annotation[
  annotation_index,
  ,
  drop = FALSE
]

cat("\nAnnotation matching summary:\n")

cat("Expression probes:", nrow(expression_matrix), "\n")

cat(
  "Successfully annotated probes:",
  sum(!is.na(matched_annotation$ElementName)),
  "\n"
)

cat(
  "Probes with gene symbols:",
  sum(
    !is.na(matched_annotation$GeneSymbols) &
      trimws(matched_annotation$GeneSymbols) != ""
  ),
  "\n"
)

cat("\nFirst five annotation matches:\n")

print(
  matched_annotation[
    1:5,
    c("ElementName", "GeneSymbols", "GeneNames")
  ]
)

# ============================================================
# 4. VERIFY SIX CANDIDATE KINASE GENES
# ============================================================

target_genes <- c(
  "CDK4",
  "CDK6",
  "DUSP1",
  "DUSP4",
  "FOS",
  "JUN"
)

cat("\nCandidate kinase annotation check:\n")

for (gene in target_genes) {

  matches <- matched_annotation[
    !is.na(matched_annotation$GeneSymbols) &
      grepl(
        paste0("(^|,\\s*)", gene, "(\\s*,|$)"),
        matched_annotation$GeneSymbols
      ),
    ,
    drop = FALSE
  ]

  cat(
    "\n",
    gene,
    ": ",
    nrow(matches),
    " probe(s)\n",
    sep = ""
  )

  if (nrow(matches) > 0) {

    print(
      matches[
        ,
        c("ElementName", "GeneSymbols", "GeneNames")
      ]
    )

  }
}

# ============================================================
# 5. SAMPLE-LEVEL QUALITY CONTROL
# ============================================================

cat("\nCalculating sample-level QC...\n")

sample_summary <- data.frame(
  Sample = colnames(expression_matrix),
  Mean = colMeans(expression_matrix, na.rm = TRUE),
  Median = apply(expression_matrix, 2, median, na.rm = TRUE),
  SD = apply(expression_matrix, 2, sd, na.rm = TRUE)
)

sample_summary[, c("Mean", "Median", "SD")] <- round(
  sample_summary[, c("Mean", "Median", "SD")],
  3
)

cat("\nSample expression summaries:\n")

print(sample_summary)

write.csv(
  sample_summary,
  "results/GSE86839_sample_summary.csv",
  row.names = FALSE
)

# Sample correlation.

sample_cor <- cor(
  expression_matrix,
  method = "pearson",
  use = "pairwise.complete.obs"
)

cat("\nSample correlation matrix:\n")

print(round(sample_cor, 3))

write.csv(
  sample_cor,
  "results/GSE86839_sample_correlation.csv"
)

# Expression distribution plot.

png(
  "results/GSE86839_sample_boxplot.png",
  width = 1400,
  height = 900
)

boxplot(
  expression_matrix,
  las = 2,
  main = "GSE86839 Sample Expression Distribution",
  ylab = "Processed expression value"
)

dev.off()

cat("\nQC files saved.\n")

# ============================================================
# 6. DEFINE BIOLOGICAL SAMPLE GROUPS
# ============================================================

# GEO sample order:
#
# GSM2309234 - Naive replicate 1
# GSM2309235 - Naive replicate 2
# GSM2309236 - Acquired-resistant replicate 1
# GSM2309237 - Acquired-resistant replicate 2
# GSM2309238 - Acquired-resistant replicate 3
# GSM2309239 - Residual replicate 1
# GSM2309240 - Residual replicate 2
# GSM2309241 - Residual replicate 3

group <- factor(
  c(
    "Naive",
    "Naive",
    "Acquired_resistant",
    "Acquired_resistant",
    "Acquired_resistant",
    "Residual",
    "Residual",
    "Residual"
  ),
  levels = c(
    "Naive",
    "Acquired_resistant",
    "Residual"
  )
)

names(group) <- colnames(expression_matrix)

cat("\nSample group assignments:\n")

print(group)

# ============================================================
# 7. CREATE DESIGN MATRIX
# ============================================================

design <- model.matrix(~ 0 + group)

colnames(design) <- levels(group)

cat("\nDesign matrix:\n")

print(design)

# ============================================================
# 8. DIFFERENTIAL EXPRESSION ANALYSIS USING LIMMA
# ============================================================

cat("\nRunning limma differential expression analysis...\n")

fit <- lmFit(
  expression_matrix,
  design
)

# Two separate comparisons:
# Acquired-resistant vs Naive
# Residual vs Naive

contrast_matrix <- makeContrasts(
  Acquired_vs_Naive = Acquired_resistant - Naive,
  Residual_vs_Naive = Residual - Naive,
  levels = design
)

fit_contrasts <- contrasts.fit(
  fit,
  contrast_matrix
)

fit_contrasts <- eBayes(
  fit_contrasts,
  trend = TRUE,
  robust = TRUE
)

# Acquired-resistant vs Naive.

acquired_results <- topTable(
  fit_contrasts,
  coef = "Acquired_vs_Naive",
  number = Inf,
  adjust.method = "BH",
  sort.by = "P"
)

# Residual vs Naive.

residual_results <- topTable(
  fit_contrasts,
  coef = "Residual_vs_Naive",
  number = Inf,
  adjust.method = "BH",
  sort.by = "P"
)

# Attach probe IDs.

acquired_results$ProbeID <- rownames(
  acquired_results
)

residual_results$ProbeID <- rownames(
  residual_results
)

# Attach gene annotations.

annotation_index <- match(
  acquired_results$ProbeID,
  matched_annotation$ElementName
)

acquired_results$GeneSymbol <-
  matched_annotation$GeneSymbols[annotation_index]

acquired_results$GeneName <-
  matched_annotation$GeneNames[annotation_index]

annotation_index <- match(
  residual_results$ProbeID,
  matched_annotation$ElementName
)

residual_results$GeneSymbol <-
  matched_annotation$GeneSymbols[annotation_index]

residual_results$GeneName <-
  matched_annotation$GeneNames[annotation_index]

# Save complete differential expression results.

write.csv(
  acquired_results,
  file.path(output_dir, "acquired_vs_naive.csv"),
  row.names = FALSE
)

write.csv(
  residual_results,
  file.path(output_dir, "residual_vs_naive.csv"),
  row.names = FALSE
)

cat("\nAcquired-resistant vs Naive:\n")

cat(
  "Significant probes (FDR < 0.05):",
  sum(acquired_results$adj.P.Val < 0.05, na.rm = TRUE),
  "\n"
)

cat("\nResidual vs Naive:\n")

cat(
  "Significant probes (FDR < 0.05):",
  sum(residual_results$adj.P.Val < 0.05, na.rm = TRUE),
  "\n"
)

# ============================================================
# 9. SIX CANDIDATE KINASE RESULTS
# ============================================================

cat("\nExtracting six kinase candidate results...\n")

extract_candidate_results <- function(results, comparison_name) {

  output <- results[
    results$GeneSymbol %in% target_genes,
    c(
      "ProbeID",
      "GeneSymbol",
      "GeneName",
      "logFC",
      "AveExpr",
      "P.Value",
      "adj.P.Val"
    ),
    drop = FALSE
  ]

  output$Comparison <- comparison_name

  output <- output[
    match(target_genes, output$GeneSymbol),
    ,
    drop = FALSE
  ]

  rownames(output) <- NULL

  return(output)
}

acquired_kinase <- extract_candidate_results(
  acquired_results,
  "Acquired-resistant vs Naive"
)

residual_kinase <- extract_candidate_results(
  residual_results,
  "Residual vs Naive"
)

kinase_results <- rbind(
  acquired_kinase,
  residual_kinase
)

write.csv(
  kinase_results,
  file.path(output_dir, "six_kinase_candidate_results.csv"),
  row.names = FALSE
)

cat("\nSix kinase candidate results:\n")

print(kinase_results)

# ============================================================
# 10. IDENTIFY MITOCHONDRIAL RIBOSOMAL PROBES
# ============================================================

cat("\nIdentifying mitochondrial ribosomal probes...\n")

mito_pattern <- "(^|,\\s*)MRP[LS][0-9]+[A-Z]?(\\s*,|$)"

mito_probes <- matched_annotation[
  !is.na(matched_annotation$GeneSymbols) &
    grepl(
      mito_pattern,
      matched_annotation$GeneSymbols
    ),
  ,
  drop = FALSE
]

cat(
  "Number of mitochondrial ribosomal probes:",
  nrow(mito_probes),
  "\n"
)

# ============================================================
# 11. EXTRACT PROBE-LEVEL MITOCHONDRIAL RESULTS
# ============================================================

acquired_mito <- acquired_results[
  acquired_results$ProbeID %in% mito_probes$ElementName,
  ,
  drop = FALSE
]

residual_mito <- residual_results[
  residual_results$ProbeID %in% mito_probes$ElementName,
  ,
  drop = FALSE
]

# ============================================================
# 12. SUMMARISE PROBE-LEVEL MITOCHONDRIAL RESULTS
# ============================================================

summarise_mito <- function(data, comparison_name) {

  cat("\n====================================\n")

  cat(comparison_name, "\n")

  cat("====================================\n")

  cat("Total mitochondrial probes:", nrow(data), "\n")

  cat(
    "Upregulated probes:",
    sum(data$logFC > 0, na.rm = TRUE),
    "\n"
  )

  cat(
    "Downregulated probes:",
    sum(data$logFC < 0, na.rm = TRUE),
    "\n"
  )

  cat(
    "Significant upregulated probes:",
    sum(
      data$logFC > 0 & data$adj.P.Val < 0.05,
      na.rm = TRUE
    ),
    "\n"
  )

  cat(
    "Significant downregulated probes:",
    sum(
      data$logFC < 0 & data$adj.P.Val < 0.05,
      na.rm = TRUE
    ),
    "\n"
  )

  cat(
    "Median logFC:",
    median(data$logFC, na.rm = TRUE),
    "\n"
  )

  cat(
    "Mean logFC:",
    mean(data$logFC, na.rm = TRUE),
    "\n"
  )

  cat("\nTop 10 mitochondrial probes:\n")

  print(
    head(
      data[
        order(data$adj.P.Val),
        c(
          "ProbeID",
          "GeneSymbol",
          "logFC",
          "P.Value",
          "adj.P.Val"
        ),
        drop = FALSE
      ],
      10
    )
  )
}

summarise_mito(
  acquired_mito,
  "Acquired-resistant vs Naive"
)

summarise_mito(
  residual_mito,
  "Residual vs Naive"
)

# Save probe-level results.

write.csv(
  acquired_mito,
  file.path(output_dir, "acquired_mitochondrial_probes.csv"),
  row.names = FALSE
)

write.csv(
  residual_mito,
  file.path(output_dir, "residual_mitochondrial_probes.csv"),
  row.names = FALSE
)

# ============================================================
# 13. CHECK UNIQUE MITOCHONDRIAL GENES
# ============================================================

cat("\nChecking mitochondrial gene annotations...\n")

mito_symbols <- trimws(
  as.character(mito_probes$GeneSymbols)
)

cat("Total mitochondrial probes:", nrow(mito_probes), "\n")

cat(
  "Unique annotation entries:",
  length(unique(mito_symbols)),
  "\n"
)

cat("\nProbe counts per annotation entry:\n")

print(
  sort(
    table(mito_symbols),
    decreasing = TRUE
  )
)

# ============================================================
# 14. CREATE PROBE-TO-GENE MAPPING
# ============================================================

cat("\nCreating mitochondrial probe-to-gene mapping...\n")

mito_probe_ids <- trimws(
  as.character(mito_probes$ElementName)
)

mito_symbol_strings <- as.character(
  mito_probes$GeneSymbols
)

mito_map_list <- lapply(
  seq_along(mito_probe_ids),
  function(i) {

    symbols <- unlist(
      strsplit(
        mito_symbol_strings[i],
        ","
      )
    )

    symbols <- trimws(symbols)

    symbols <- symbols[
      grepl(
        "^MRPL[0-9]+[A-Z]?$|^MRPS[0-9]+[A-Z]?$",
        symbols
      )
    ]

    if (length(symbols) == 0) {
      return(NULL)
    }

    data.frame(
      ElementName = mito_probe_ids[i],
      GeneSymbol = symbols,
      stringsAsFactors = FALSE
    )
  }
)

mito_map <- do.call(
  rbind,
  mito_map_list
)

mito_map <- unique(mito_map)

rownames(mito_map) <- NULL

cat(
  "Probe-to-gene mapping rows:",
  nrow(mito_map),
  "\n"
)

cat(
  "Unique mitochondrial genes:",
  length(unique(mito_map$GeneSymbol)),
  "\n"
)

write.csv(
  mito_map,
  file.path(output_dir, "mitochondrial_probe_gene_mapping.csv"),
  row.names = FALSE
)

# ============================================================
# 15. MATCH MITOCHONDRIAL PROBES TO EXPRESSION MATRIX
# ============================================================

cat("\nMatching mitochondrial probes to expression matrix...\n")

expression_probe_ids <- trimws(
  as.character(rownames(expression_matrix))
)

selected_probe_ids <- trimws(
  as.character(mito_map$ElementName)
)

probe_index <- match(
  selected_probe_ids,
  expression_probe_ids
)

cat(
  "Total mapping rows:",
  length(selected_probe_ids),
  "\n"
)

cat(
  "Successfully matched probes:",
  sum(!is.na(probe_index)),
  "\n"
)

keep <- !is.na(probe_index)

if (sum(keep) == 0) {
  stop(
    "No mitochondrial probes matched the expression matrix. ",
    "Check the annotation IDs."
  )
}

matched_probe_index <- probe_index[keep]

matched_gene_symbols <- mito_map$GeneSymbol[keep]

mito_expression <- expression_matrix[
  matched_probe_index,
  ,
  drop = FALSE
]

cat(
  "Matched mitochondrial expression rows:",
  nrow(mito_expression),
  "\n"
)

# ============================================================
# 16. AVERAGE MULTIPLE PROBES PER GENE
# ============================================================

cat("\nAveraging probes belonging to the same gene...\n")

gene_expression <- avereps(
  mito_expression,
  ID = matched_gene_symbols
)

cat(
  "Unique genes in gene-level matrix:",
  nrow(gene_expression),
  "\n"
)

cat(
  "Number of samples:",
  ncol(gene_expression),
  "\n"
)

cat("\nGene expression matrix dimensions:\n")

print(dim(gene_expression))

cat("\nFirst five genes:\n")

print(head(rownames(gene_expression)))

if (nrow(gene_expression) == 0) {
  stop("Gene-level expression matrix is empty.")
}

write.csv(
  gene_expression,
  file.path(
    output_dir,
    "mitochondrial_gene_expression_matrix.csv"
  )
)

# ============================================================
# 17. RUN LIMMA AT GENE LEVEL
# ============================================================

cat("\nRunning gene-level limma analysis...\n")

gene_fit <- lmFit(
  gene_expression,
  design
)

gene_fit_contrasts <- contrasts.fit(
  gene_fit,
  contrast_matrix
)

gene_fit_contrasts <- eBayes(
  gene_fit_contrasts,
  trend = TRUE,
  robust = TRUE
)

# Acquired-resistant vs Naive.

gene_acquired_results <- topTable(
  gene_fit_contrasts,
  coef = "Acquired_vs_Naive",
  number = Inf,
  adjust.method = "BH",
  sort.by = "P"
)

gene_acquired_results$GeneSymbol <- rownames(
  gene_acquired_results
)

# Residual vs Naive.

gene_residual_results <- topTable(
  gene_fit_contrasts,
  coef = "Residual_vs_Naive",
  number = Inf,
  adjust.method = "BH",
  sort.by = "P"
)

gene_residual_results$GeneSymbol <- rownames(
  gene_residual_results
)

# ============================================================
# 18. SAVE GENE-LEVEL RESULTS
# ============================================================

write.csv(
  gene_acquired_results,
  file.path(
    output_dir,
    "acquired_mitochondrial_gene_level.csv"
  ),
  row.names = FALSE
)

write.csv(
  gene_residual_results,
  file.path(
    output_dir,
    "residual_mitochondrial_gene_level.csv"
  ),
  row.names = FALSE
)

# ============================================================
# 19. SUMMARISE GENE-LEVEL RESULTS
# ============================================================

summarise_gene_level <- function(data, comparison_name) {

  cat("\n====================================\n")

  cat("GENE-LEVEL:", comparison_name, "\n")

  cat("====================================\n")

  cat("Total genes:", nrow(data), "\n")

  cat(
    "Genes with positive logFC:",
    sum(data$logFC > 0, na.rm = TRUE),
    "\n"
  )

  cat(
    "Genes with negative logFC:",
    sum(data$logFC < 0, na.rm = TRUE),
    "\n"
  )

  cat(
    "Significantly increased genes (FDR < 0.05):",
    sum(
      data$logFC > 0 & data$adj.P.Val < 0.05,
      na.rm = TRUE
    ),
    "\n"
  )

  cat(
    "Significantly decreased genes (FDR < 0.05):",
    sum(
      data$logFC < 0 & data$adj.P.Val < 0.05,
      na.rm = TRUE
    ),
    "\n"
  )

  cat(
    "Median logFC:",
    median(data$logFC, na.rm = TRUE),
    "\n"
  )

  cat(
    "Mean logFC:",
    mean(data$logFC, na.rm = TRUE),
    "\n"
  )

  cat("\nTop 15 genes by adjusted p-value:\n")

  print(
    head(
      data[
        order(data$adj.P.Val),
        c(
          "GeneSymbol",
          "logFC",
          "P.Value",
          "adj.P.Val"
        ),
        drop = FALSE
      ],
      15
    )
  )
}

summarise_gene_level(
  gene_acquired_results,
  "Acquired-resistant vs Naive"
)

summarise_gene_level(
  gene_residual_results,
  "Residual vs Naive"
)

# ============================================================
# 20. CREATE COMBINED MITOCHONDRIAL GENE SUMMARY
# ============================================================

gene_acquired_summary <- gene_acquired_results[
  ,
  c(
    "GeneSymbol",
    "logFC",
    "P.Value",
    "adj.P.Val"
  ),
  drop = FALSE
]

gene_acquired_summary$Comparison <-
  "Acquired-resistant vs Naive"

gene_residual_summary <- gene_residual_results[
  ,
  c(
    "GeneSymbol",
    "logFC",
    "P.Value",
    "adj.P.Val"
  ),
  drop = FALSE
]

gene_residual_summary$Comparison <-
  "Residual vs Naive"

final_mito_summary <- rbind(
  gene_acquired_summary,
  gene_residual_summary
)

write.csv(
  final_mito_summary,
  file.path(
    output_dir,
    "final_mitochondrial_gene_summary.csv"
  ),
  row.names = FALSE
)

# ============================================================
# 21. FINAL COMPLETION MESSAGE
# ============================================================

cat("\n")

cat("====================================================\n")

cat("GSE86839 ANALYSIS COMPLETED SUCCESSFULLY\n")

cat("====================================================\n")

cat("\nOutput folder:", output_dir, "\n")

cat("\nGenerated output files:\n")

cat("1. acquired_vs_naive.csv\n")

cat("2. residual_vs_naive.csv\n")

cat("3. six_kinase_candidate_results.csv\n")

cat("4. acquired_mitochondrial_probes.csv\n")

cat("5. residual_mitochondrial_probes.csv\n")

cat("6. mitochondrial_probe_gene_mapping.csv\n")

cat("7. mitochondrial_gene_expression_matrix.csv\n")

cat("8. acquired_mitochondrial_gene_level.csv\n")

cat("9. residual_mitochondrial_gene_level.csv\n")

cat("10. final_mitochondrial_gene_summary.csv\n")

cat("\nAnalysis finished successfully!\n")
