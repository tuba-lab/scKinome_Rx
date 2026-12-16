
# ============================================================
# GSE86839: FULL GENE-LEVEL DIFFERENTIAL EXPRESSION ANALYSIS
# Platform: GPL16686
# Method: limma
#
# Comparisons:
# 1. Acquired-resistant vs Naive
# 2. Residual vs Naive
#
# Multiple probes per gene are averaged using limma::avereps.
# Multi-gene annotations are excluded.
# ============================================================

library(limma)

cat("limma version:", as.character(packageVersion("limma")), "\n")

# ------------------------------------------------------------
# 1. FILE PATHS
# ------------------------------------------------------------

expression_file <- "data/GSE86839_series_matrix.txt.gz"
annotation_file <- "data/GPL16686_Gemma_annotation.tsv.txt"

output_dir <- "results/GSE86839_gene_level_limma"

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------
# 2. LOAD EXPRESSION MATRIX
# ------------------------------------------------------------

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

expression_matrix <- as.matrix(expression_data[, -1, drop = FALSE])
rownames(expression_matrix) <- probe_ids
storage.mode(expression_matrix) <- "numeric"

if (anyDuplicated(rownames(expression_matrix))) {
  stop("Duplicate probe IDs detected.")
}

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
  stop("Sample IDs or sample order differ from expected GEO order.")
}

cat("Expression matrix:", nrow(expression_matrix), "probes x",
    ncol(expression_matrix), "samples\n")

# ------------------------------------------------------------
# 3. LOAD GPL16686 ANNOTATION
# ------------------------------------------------------------

cat("\nLoading GPL16686 annotation...\n")

annotation <- read.delim(
  annotation_file,
  header = TRUE,
  sep = "\t",
  comment.char = "#",
  check.names = FALSE,
  stringsAsFactors = FALSE
)

required_columns <- c("ElementName", "GeneSymbols", "GeneNames")

if (!all(required_columns %in% colnames(annotation))) {
  stop("Required annotation columns are missing.")
}

annotation$ElementName <- trimws(as.character(annotation$ElementName))
annotation$GeneSymbols <- trimws(as.character(annotation$GeneSymbols))
annotation$GeneNames <- as.character(annotation$GeneNames)

annotation_index <- match(
  rownames(expression_matrix),
  annotation$ElementName
)

matched_annotation <- annotation[annotation_index, , drop = FALSE]

# ------------------------------------------------------------
# 4. FILTER PROBE-TO-GENE ANNOTATIONS
# ------------------------------------------------------------

gene_symbols <- trimws(as.character(matched_annotation$GeneSymbols))

valid_annotation <- (
  !is.na(gene_symbols) &
  gene_symbols != "" &
  !grepl("\\|", gene_symbols)
)

filtered_expression <- expression_matrix[valid_annotation, , drop = FALSE]

filtered_symbols <- gene_symbols[valid_annotation]

filtered_mapping <- data.frame(
  Probe_ID = rownames(filtered_expression),
  Gene_Symbol = filtered_symbols,
  Gene_Name = matched_annotation$GeneNames[valid_annotation],
  stringsAsFactors = FALSE
)

cat("\nAnnotation filtering:\n")
cat("Original probes:", nrow(expression_matrix), "\n")
cat("Single-gene annotated probes:", nrow(filtered_expression), "\n")
cat("Excluded probes:", sum(!valid_annotation), "\n")

# ------------------------------------------------------------
# 5. COLLAPSE MULTIPLE PROBES TO ONE GENE
# ------------------------------------------------------------

cat("\nCollapsing multiple probes per gene...\n")

gene_expression <- limma::avereps(
  filtered_expression,
  ID = filtered_symbols
)

cat("Gene-level matrix dimensions:",
    nrow(gene_expression), "genes x",
    ncol(gene_expression), "samples\n")

if (anyDuplicated(rownames(gene_expression))) {
  stop("Duplicate gene symbols remain after probe collapsing.")
}

write.csv(
  gene_expression,
  file.path(output_dir, "GSE86839_gene_expression_matrix.csv")
)

write.csv(
  filtered_mapping,
  file.path(output_dir, "GSE86839_probe_gene_mapping.csv"),
  row.names = FALSE
)

# ------------------------------------------------------------
# 6. DEFINE SAMPLE GROUPS
# ------------------------------------------------------------

group <- factor(
  c(
    "Naive",
    "Naive",
    "Acquired",
    "Acquired",
    "Acquired",
    "Residual",
    "Residual",
    "Residual"
  ),
  levels = c("Naive", "Acquired", "Residual")
)

names(group) <- colnames(gene_expression)

metadata <- data.frame(
  Sample = colnames(gene_expression),
  Group = as.character(group)
)

write.csv(
  metadata,
  file.path(output_dir, "sample_metadata.csv"),
  row.names = FALSE
)

cat("\nSample group counts:\n")
print(table(group))

# ------------------------------------------------------------
# 7. DESIGN MATRIX
# ------------------------------------------------------------

design <- model.matrix(~ 0 + group)
colnames(design) <- levels(group)

rownames(design) <- colnames(gene_expression)

print(design)

# ------------------------------------------------------------
# 8. FIT LIMMA MODEL
# ------------------------------------------------------------

cat("\nFitting gene-level limma model...\n")

fit <- lmFit(gene_expression, design)

contrast_matrix <- makeContrasts(
  Acquired_vs_Naive = Acquired - Naive,
  Residual_vs_Naive = Residual - Naive,
  levels = design
)

fit_contrasts <- contrasts.fit(fit, contrast_matrix)

fit_final <- eBayes(
  fit_contrasts,
  trend = TRUE,
  robust = TRUE
)

# ------------------------------------------------------------
# 9. EXTRACT FULL GENE-LEVEL RESULTS
# ------------------------------------------------------------

acquired_results <- topTable(
  fit_final,
  coef = "Acquired_vs_Naive",
  number = Inf,
  adjust.method = "BH",
  sort.by = "P"
)

residual_results <- topTable(
  fit_final,
  coef = "Residual_vs_Naive",
  number = Inf,
  adjust.method = "BH",
  sort.by = "P"
)

acquired_results$Gene_Symbol <- rownames(acquired_results)
residual_results$Gene_Symbol <- rownames(residual_results)

write.csv(
  acquired_results,
  file.path(output_dir, "acquired_vs_naive_gene_level.csv"),
  row.names = FALSE
)

write.csv(
  residual_results,
  file.path(output_dir, "residual_vs_naive_gene_level.csv"),
  row.names = FALSE
)

# ------------------------------------------------------------
# 10. SIX KINASE CANDIDATES
# ------------------------------------------------------------

kinase_candidates <- c(
  "CDK4",
  "CDK6",
  "DUSP1",
  "DUSP4",
  "FOS",
  "JUN"
)

acquired_kinases <- acquired_results[
  acquired_results$Gene_Symbol %in% kinase_candidates,
]

residual_kinases <- residual_results[
  residual_results$Gene_Symbol %in% kinase_candidates,
]

acquired_kinases$Comparison <- "Acquired_vs_Naive"
residual_kinases$Comparison <- "Residual_vs_Naive"

kinase_results <- rbind(
  acquired_kinases,
  residual_kinases
)

write.csv(
  kinase_results,
  file.path(output_dir, "six_kinase_gene_level_results.csv"),
  row.names = FALSE
)

# ------------------------------------------------------------
# 11. MITOCHONDRIAL RIBOSOMAL GENES
# ------------------------------------------------------------

mito_pattern <- "^MRPL[0-9]+[A-Z]?$|^MRPS[0-9]+[A-Z]?$"

mito_genes <- grep(
  mito_pattern,
  rownames(gene_expression),
  value = TRUE
)

cat("\nMitochondrial ribosomal genes found:",
    length(mito_genes), "\n")

acquired_mito <- acquired_results[
  acquired_results$Gene_Symbol %in% mito_genes,
]

residual_mito <- residual_results[
  residual_results$Gene_Symbol %in% mito_genes,
]

write.csv(
  acquired_mito,
  file.path(output_dir, "acquired_mitochondrial_gene_level.csv"),
  row.names = FALSE
)

write.csv(
  residual_mito,
  file.path(output_dir, "residual_mitochondrial_gene_level.csv"),
  row.names = FALSE
)

# ------------------------------------------------------------
# 12. COMBINED MITOCHONDRIAL SUMMARY
# ------------------------------------------------------------

acquired_mito$Comparison <- "Acquired_vs_Naive"
residual_mito$Comparison <- "Residual_vs_Naive"

combined_mito <- rbind(acquired_mito, residual_mito)

write.csv(
  combined_mito,
  file.path(output_dir, "combined_mitochondrial_gene_summary.csv"),
  row.names = FALSE
)

# ------------------------------------------------------------
# 13. SUMMARY
# ------------------------------------------------------------

cat("\n========================================\n")
cat("FULL GENE-LEVEL ANALYSIS COMPLETED\n")
cat("========================================\n")

cat("Total genes analysed:", nrow(gene_expression), "\n")

cat(
  "Acquired vs Naive significant genes (FDR < 0.05):",
  sum(acquired_results$adj.P.Val < 0.05, na.rm = TRUE),
  "\n"
)

cat(
  "Residual vs Naive significant genes (FDR < 0.05):",
  sum(residual_results$adj.P.Val < 0.05, na.rm = TRUE),
  "\n"
)

cat("\nSix kinase candidate results:\n")
print(
  kinase_results[
    ,
    c("Gene_Symbol", "Comparison", "logFC", "P.Value", "adj.P.Val")
  ]
)

cat("\nMitochondrial gene counts:\n")
cat("Acquired comparison:", nrow(acquired_mito), "\n")
cat("Residual comparison:", nrow(residual_mito), "\n")

cat("\nOutput folder:", output_dir, "\n")
cat("\nAnalysis finished successfully.\n")
