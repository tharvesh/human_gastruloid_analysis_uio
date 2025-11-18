#!/usr/bin/env Rscript

# =============================================================================
# Pseudobulk Analysis for 2D Samples (301)
# =============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(scuttle)
  library(SingleCellExperiment)
  library(DESeq2)
  library(tidyr)
  library(dplyr)
})

# -----------------------------------------------------------------------------
# Configuration
# -----------------------------------------------------------------------------
DATA_DIR <- "301_transfer_labels_2d_samples"
OUTPUT_DIR <- "301_2d_samples_pseudobulk"
ALPHA_THRESHOLD <- 0.05
MIN_FEATURE_COUNT <- 10
MIN_SAMPLE_OCCURRENCE <- 2

# Create output directory
if (!dir.exists(OUTPUT_DIR)) {
  dir.create(OUTPUT_DIR, recursive = TRUE)
}

# -----------------------------------------------------------------------------
# Helpers
# -----------------------------------------------------------------------------
list_condition_dirs <- function(data_dir) {
  entries <- list.files(data_dir, full.names = TRUE, recursive = FALSE)
  is_dir <- entries[file.info(entries)$isdir]
  sort(basename(is_dir))
}

find_seurat_rds <- function(condition) {
  cond_dir <- file.path(DATA_DIR, condition)
  rds_files <- list.files(cond_dir, pattern = "\\.rds$", full.names = TRUE, ignore.case = TRUE)
  rds_files <- rds_files[order(basename(rds_files))]
  if (length(rds_files) == 0) {
    stop("No RDS files found for condition ", condition)
  }
  rds_files[1]
}

load_condition_object <- function(condition) {
  rds_path <- find_seurat_rds(condition)
  cat("Loading condition:", condition, "from", basename(rds_path), "\n")
  seu <- readRDS(rds_path)
  if (!inherits(seu, "Seurat")) {
    stop("File ", basename(rds_path), " for condition ", condition, " does not contain a Seurat object")
  }
  DefaultAssay(seu) <- "RNA"
  seu$condition <- condition
  if (!"sample_id" %in% colnames(seu@meta.data) || all(is.na(seu$sample_id))) {
    seu$sample_id <- condition
  }
  seu$sample_id <- as.character(seu$sample_id)
  seu$cluster_id <- as.character(Idents(seu))
  seu
}

make_condition_code <- function(condition) {
  paste0("C", toupper(gsub("[^A-Za-z0-9]", "", condition)))
}

# -----------------------------------------------------------------------------
# Core workflow
# -----------------------------------------------------------------------------
load_and_merge_conditions <- function(cond1, cond2, condition_objects) {
  seu1 <- condition_objects[[cond1]]
  seu2 <- condition_objects[[cond2]]
  seu_merged <- merge(
    seu1,
    y = seu2,
    add.cell.ids = c(cond1, cond2),
    project = paste0(cond1, "_vs_", cond2)
  )

  seu_merged$condition <- factor(seu_merged$condition, levels = c(cond1, cond2))

  cond_codes <- c(make_condition_code(cond1), make_condition_code(cond2))
  seu_merged$cond_code <- plyr::mapvalues(
    seu_merged$condition,
    from = c(cond1, cond2),
    to = cond_codes
  )

  seu_merged$sample_id <- factor(seu_merged$sample_id)
  seu_merged$cluster_id <- factor(seu_merged$cluster_id)
  seu_merged
}

generate_pseudobulk <- function(seu_obj) {
  cat("Generating pseudobulk expression matrix...\n")

  pb <- AggregateExpression(
    seu_obj,
    assays = "RNA",
    slot = "counts",
    group.by = c("cond_code", "cluster_id"),
    return.seurat = FALSE
  )

  mat <- pb$RNA

  samp <- data.frame(sample = colnames(mat))
  samp$cond_code <- sub("^(C[[:alnum:]]+)_.*$", "\\1", samp$sample)
  samp$cluster_id <- sub("^[^_]+_", "", samp$sample)
  samp$cond_code <- factor(samp$cond_code, levels = unique(samp$cond_code))
  samp$cluster_id <- factor(samp$cluster_id)

  cat("Sample distribution:\n")
  print(table(samp$cond_code))

  replicate_counts <- table(samp$cond_code)

  return(list(matrix = mat, metadata = samp, replicates = replicate_counts))
}

run_deseq2_analysis <- function(mat, samp, comparison_name, replicate_counts) {
  cat("Running DESeq2 analysis for", comparison_name, "\n")

  if (any(replicate_counts < MIN_SAMPLE_OCCURRENCE)) {
    warning("One or more conditions have fewer than ", MIN_SAMPLE_OCCURRENCE,
            " replicates. Results may not be reliable.")
  }

  dds <- DESeqDataSetFromMatrix(
    countData = round(mat),
    colData = samp,
    design = ~ cond_code
  )

  keep <- rowSums(counts(dds) >= MIN_FEATURE_COUNT) >= MIN_SAMPLE_OCCURRENCE
  dds <- dds[keep, ]
  cat("Kept", nrow(dds), "genes after filtering\n")

  dds <- DESeq(dds)

  cond_levels <- levels(samp$cond_code)
  comparison_name_deseq <- paste0("cond_code_", cond_levels[2], "_vs_", cond_levels[1])

  res <- results(dds, name = comparison_name_deseq, alpha = ALPHA_THRESHOLD)
  res <- lfcShrink(dds, coef = comparison_name_deseq, type = "apeglm")

  res_df <- as.data.frame(res)
  res_df$gene <- rownames(res_df)
  res_df <- res_df |> arrange(padj, desc(abs(log2FoldChange)))

  sig_genes <- subset(res_df, !is.na(padj) & padj <= ALPHA_THRESHOLD)
  cat("Found", nrow(sig_genes), "significantly differentially expressed genes\n")

  list(dds = dds, results = res_df, significant = sig_genes,
       replicate_counts = replicate_counts)
}

save_results_only <- function(deseq_results, comparison_name) {
  cat("Saving results for", comparison_name, "\n")

  comp_dir <- file.path(OUTPUT_DIR, comparison_name)
  if (!dir.exists(comp_dir)) {
    dir.create(comp_dir, recursive = TRUE)
  }

  write.csv(
    deseq_results$results,
    file.path(comp_dir, paste0(comparison_name, "_all_results.csv")),
    row.names = FALSE
  )

  write.csv(
    deseq_results$significant,
    file.path(comp_dir, paste0(comparison_name, "_significant_genes.csv")),
    row.names = FALSE
  )

  saveRDS(
    deseq_results$dds,
    file.path(comp_dir, paste0(comparison_name, "_deseq2_object.RDS"))
  )

  cat("✓ Results saved successfully for", comparison_name, "\n")
}

# -----------------------------------------------------------------------------
# Main analysis
# -----------------------------------------------------------------------------
cat("Starting pseudobulk analysis for 2D samples...\n")

conditions <- list_condition_dirs(DATA_DIR)
if (length(conditions) < 2) {
  stop("Need at least two condition directories to perform comparisons.")
}

cat("Found conditions:", paste(conditions, collapse = ", "), "\n")

condition_objects <- lapply(conditions, load_condition_object)
names(condition_objects) <- conditions

comparisons <- combn(conditions, 2, simplify = FALSE)
comparison_names <- vapply(
  comparisons,
  function(x) {
    paste0(make_condition_code(x[1]), "_vs_", make_condition_code(x[2]))
  },
  character(1)
)

cat("Found", length(comparisons), "pairwise comparisons:\n")
for (i in seq_along(comparisons)) {
  cat("  ", i, ":", comparison_names[i], "\n")
}

all_results <- list()

for (i in seq_along(comparisons)) {
  comp <- comparisons[[i]]
  comp_name <- comparison_names[i]

  cat("\nProcessing comparison:", comp_name, "\n")

  tryCatch({
    seu_merged <- load_and_merge_conditions(comp[1], comp[2], condition_objects)

    pb_data <- generate_pseudobulk(seu_merged)

    deseq_results <- run_deseq2_analysis(pb_data$matrix, pb_data$metadata, comp_name, pb_data$replicates)

    save_results_only(deseq_results, comp_name)

    all_results[[comp_name]] <- deseq_results

    cat("✓ Successfully completed analysis for", comp_name, "\n")
  }, error = function(e) {
    cat("✗ Error in analysis for", comp_name, ":", e$message, "\n")
  })
}

if (length(all_results) > 0) {
  summary_df <- data.frame(
    Comparison = names(all_results),
    Total_Genes = sapply(all_results, function(x) nrow(x$results)),
    Significant_Genes = sapply(all_results, function(x) nrow(x$significant)),
    Upregulated = sapply(all_results, function(x) sum(x$significant$log2FoldChange > 0, na.rm = TRUE)),
    Downregulated = sapply(all_results, function(x) sum(x$significant$log2FoldChange < 0, na.rm = TRUE)),
    stringsAsFactors = FALSE
  )

  summary_path <- file.path(OUTPUT_DIR, "summary_statistics.csv")
  write.csv(summary_df, summary_path, row.names = FALSE)

  cat("\nANALYSIS SUMMARY:\n")
  print(summary_df)
}

cat("\nAnalysis completed! Check the", OUTPUT_DIR, "directory for results.\n")


