
# ============================================================
# GSE86839: Acquired-resistant vs Residual cells
# Gene-level differential expression using limma
#
# Positive logFC = higher expression in Acquired-resistant
# Negative logFC = higher expression in Residual
# ============================================================

suppressPackageStartupMessages({
  library(limma)
})

# 1. Project paths
project_dir <- getwd()

input_dir <- file.path(
  project_dir, "results", "GSE86839_gene_level_limma"
)

output_dir <- file.path(
  project_dir, "results", "GSE86839_acquired_vs_residual"
)

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# 2. Read previously generated gene-level matrix and metadata
expression_file <- file.path(
  input_dir, "GSE86839_gene_expression_matrix.csv"
)

metadata_file <- file.path(
  input_dir, "sample_metadata.csv"
)

if (!file.exists(expression_file) || !file.exists(metadata_file)) {
  stop("Input files not found. Check the input directory.")
}

expr_data <- read.csv(
  expression_file,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

metadata <- read.csv(
  metadata_file,
  stringsAsFactors = FALSE
)

# 3. Extract expression matrix
gene_symbols <- expr_data[[1]]

expr_matrix <- as.matrix(expr_data[, -1, drop = FALSE])
rownames(expr_matrix) <- gene_symbols
storage.mode(expr_matrix) <- "numeric"

# 4. Verify sample metadata
print("Metadata columns:")
print(colnames(metadata))

print("Sample metadata:")
print(metadata)

# Expected groups: Naive, Acquired, Residual
# Use the group labels and sample IDs from the existing metadata.

if (!all(colnames(expr_matrix) %in% metadata$Sample)) {
  stop("Sample IDs in expression matrix do not match metadata$Sample.")
}

metadata <- metadata[
  match(colnames(expr_matrix), metadata$Sample),
]

if (any(is.na(metadata$Group))) {
  stop("Some samples have missing group labels.")
}

# 5. Keep only acquired-resistant and residual samples
keep <- metadata$Group %in% c("Acquired", "Residual")

expr_matrix <- expr_matrix[, keep, drop = FALSE]
metadata <- metadata[keep, , drop = FALSE]

metadata$Group <- factor(
  metadata$Group,
  levels = c("Residual", "Acquired")
)

print("Samples included:")
print(metadata)

print("Group counts:")
print(table(metadata$Group))

if (any(table(metadata$Group) < 2)) {
  stop("At least two samples per group are required.")
}

# 6. Fit limma model
design <- model.matrix(~ 0 + Group, data = metadata)
colnames(design) <- levels(metadata$Group)

fit <- lmFit(expr_matrix, design)

# Acquired minus Residual
contrast_matrix <- makeContrasts(
  Acquired_vs_Residual = Acquired - Residual,
  levels = design
)

fit_contrast <- contrasts.fit(fit, contrast_matrix)
fit_contrast <- eBayes(
  fit_contrast,
  trend = TRUE,
  robust = TRUE
)

# 7. Export genome-wide results
results <- topTable(
  fit_contrast,
  coef = "Acquired_vs_Residual",
  number = Inf,
  adjust.method = "BH",
  sort.by = "P"
)

results$Gene_Symbol <- rownames(results)

results <- results[
  , c("Gene_Symbol", setdiff(colnames(results), "Gene_Symbol"))
]

write.csv(
  results,
  file.path(output_dir, "Acquired_vs_Residual_all_genes.csv"),
  row.names = FALSE
)

# Significant genes
significant <- results[
  !is.na(results$adj.P.Val) & results$adj.P.Val < 0.05,
]

write.csv(
  significant,
  file.path(output_dir, "Acquired_vs_Residual_significant_genes.csv"),
  row.names = FALSE
)

# 8. Six kinase candidates
kinase_genes <- c(
  "CDK4", "CDK6", "DUSP1",
  "DUSP4", "FOS", "JUN"
)

kinase_results <- results[
  results$Gene_Symbol %in% kinase_genes,
]

write.csv(
  kinase_results,
  file.path(output_dir, "six_kinase_direct_comparison.csv"),
  row.names = FALSE
)

# 9. Mitochondrial ribosomal genes
mito_genes <- grep(
  "^MRPL[0-9]+[A-Z]?$|^MRPS[0-9]+[A-Z]?$",
  results$Gene_Symbol,
  value = TRUE
)

mito_results <- results[
  results$Gene_Symbol %in% mito_genes,
]

write.csv(
  mito_results,
  file.path(output_dir, "mitochondrial_direct_comparison.csv"),
  row.names = FALSE
)

# 10. Summary
cat("\n========================================\n")
cat("ACQUIRED-RESISTANT vs RESIDUAL SUMMARY\n")
cat("========================================\n")

cat("Total genes tested:", nrow(results), "\n")
cat("Significant genes (FDR < 0.05):", nrow(significant), "\n")

cat(
  "Significant genes higher in acquired:",
  sum(significant$logFC > 0), "\n"
)

cat(
  "Significant genes higher in residual:",
  sum(significant$logFC < 0), "\n"
)

cat("\nSix kinase candidates:\n")
print(kinase_results)

cat("\nMitochondrial ribosomal genes:\n")
cat("Genes tested:", nrow(mito_results), "\n")
cat(
  "Higher in acquired:",
  sum(mito_results$logFC > 0, na.rm = TRUE), "\n"
)
cat(
  "Higher in residual:",
  sum(mito_results$logFC < 0, na.rm = TRUE), "\n"
)
cat(
  "Significantly higher in acquired:",
  sum(mito_results$adj.P.Val < 0.05 &
        mito_results$logFC > 0, na.rm = TRUE), "\n"
)
cat(
  "Significantly higher in residual:",
  sum(mito_results$adj.P.Val < 0.05 &
        mito_results$logFC < 0, na.rm = TRUE), "\n"
)

cat("\nAnalysis completed successfully!\n")
cat("Results saved in:", output_dir, "\n")
