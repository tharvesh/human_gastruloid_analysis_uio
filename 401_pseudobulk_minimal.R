# =============================================================================
# Minimal Pseudobulk Analysis - Results Only
# =============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(scuttle)
  library(SingleCellExperiment)
  library(DESeq2)
  library(tidyr)
  library(dplyr)
})

# Configuration
DATA_DIR <- "105_integrate_samples_within_conditions"
OUTPUT_DIR <- "401_pseudobulk_results"
ALPHA_THRESHOLD <- 0.05

# Create output directory
if (!dir.exists(OUTPUT_DIR)) {
  dir.create(OUTPUT_DIR, recursive = TRUE)
}

# Load and merge conditions
load_and_merge_conditions <- function(cond1, cond2) {
  cat("Loading conditions:", cond1, "vs", cond2, "\n")
  
  seu1 <- readRDS(file.path(DATA_DIR, paste0("105_seurat_integrated_", cond1, "_pipeline_complete.RDS")))
  seu2 <- readRDS(file.path(DATA_DIR, paste0("105_seurat_integrated_", cond2, "_pipeline_complete.RDS")))
  
  seu_merged <- merge(seu1, y = seu2, project = paste0(cond1, "_vs_", cond2))
  DefaultAssay(seu_merged) <- "RNA"
  
  # Set up metadata
  seu_merged$condition <- factor(seu_merged$condition, levels = c(cond1, cond2))
  
  # Create shortened condition codes
  cond1_short <- paste0("C", gsub("condition_", "", cond1) |> gsub("_", "", x = _))
  cond2_short <- paste0("C", gsub("condition_", "", cond2) |> gsub("_", "", x = _))
  
  seu_merged$cond_code <- plyr::mapvalues(seu_merged$condition,
                                         from = c(cond1, cond2),
                                         to = c(cond1_short, cond2_short))
  
  return(seu_merged)
}

# Generate pseudobulk
generate_pseudobulk <- function(seu_obj) {
  cat("Generating pseudobulk expression matrix...\n")
  
  pb <- AggregateExpression(
    seu_obj,
    assays = "RNA",
    slot = "counts",
    group.by = c("cond_code","sample_id"),
    return.seurat = FALSE
  )
  
  mat <- pb$RNA
  
  # Build sample metadata
  samp <- data.frame(sample = colnames(mat))
  cond_codes <- unique(sub("^(C\\d+)_.*$", "\\1", samp$sample))
  samp$cond_code <- sub("^(C\\d+)_.*$", "\\1", samp$sample)
  samp$sample_id <- sub("^(C\\d+)_", "", samp$sample)
  samp$cond_code <- factor(samp$cond_code, levels = cond_codes)
  samp$sample_id <- factor(samp$sample_id)
  
  cat("Sample distribution:\n")
  print(table(samp$cond_code))
  
  return(list(matrix = mat, metadata = samp))
}

# Run DESeq2
run_deseq2_analysis <- function(mat, samp, comparison_name) {
  cat("Running DESeq2 analysis for", comparison_name, "\n")
  
  dds <- DESeqDataSetFromMatrix(
    countData = round(mat),
    colData = samp,
    design = ~ cond_code
  )
  
  # Prefilter
  keep <- rowSums(counts(dds) >= 10) >= 2
  dds <- dds[keep, ]
  cat("Kept", nrow(dds), "genes after filtering\n")
  
  # Run DESeq2
  dds <- DESeq(dds)
  
  # Get results
  cond_levels <- levels(samp$cond_code)
  comparison_name_deseq <- paste0("cond_code_", cond_levels[2], "_vs_", cond_levels[1])
  
  res <- results(dds, name = comparison_name_deseq, alpha = ALPHA_THRESHOLD)
  res <- lfcShrink(dds, coef = comparison_name_deseq, type = "apeglm")
  
  # Format results
  res_df <- as.data.frame(res)
  res_df$gene <- rownames(res_df)
  res_df <- res_df |> arrange(padj, desc(abs(log2FoldChange)))
  
  sig_genes <- subset(res_df, !is.na(padj) & padj <= ALPHA_THRESHOLD)
  cat("Found", nrow(sig_genes), "significantly differentially expressed genes\n")
  
  return(list(dds = dds, results = res_df, significant = sig_genes))
}

# Save results only
save_results_only <- function(deseq_results, comparison_name) {
  cat("Saving results for", comparison_name, "\n")
  
  comp_dir <- file.path(OUTPUT_DIR, comparison_name)
  if (!dir.exists(comp_dir)) {
    dir.create(comp_dir, recursive = TRUE)
  }
  
  # Save CSV files
  write.csv(deseq_results$results, 
            file.path(comp_dir, paste0(comparison_name, "_all_results.csv")),
            row.names = FALSE)
  
  write.csv(deseq_results$significant, 
            file.path(comp_dir, paste0(comparison_name, "_significant_genes.csv")),
            row.names = FALSE)
  
  # Save DESeq2 object
  saveRDS(deseq_results$dds, file.path(comp_dir, paste0(comparison_name, "_deseq2_object.RDS")))
  
  cat("✓ Results saved successfully for", comparison_name, "\n")
}

# Main analysis
cat("Starting minimal pseudobulk analysis...\n")

conditions <- c("condition_2_1", "condition_3_1", "condition_3_2")
comparisons <- combn(conditions, 2, simplify = FALSE)

comparison_names <- sapply(comparisons, function(x) {
  cond1_short <- paste0("C", gsub("condition_", "", x[1]) |> gsub("_", "", x = _))
  cond2_short <- paste0("C", gsub("condition_", "", x[2]) |> gsub("_", "", x = _))
  paste0(cond1_short, "_vs_", cond2_short)
})

cat("Found", length(comparisons), "pairwise comparisons:\n")
for (i in seq_along(comparisons)) {
  cat("  ", i, ":", comparison_names[i], "\n")
}

# Run analysis
all_results <- list()
for (i in seq_along(comparisons)) {
  comp <- comparisons[[i]]
  comp_name <- comparison_names[i]
  
  cat("\nProcessing comparison:", comp_name, "\n")
  
  tryCatch({
    # Load and merge data
    seu_merged <- load_and_merge_conditions(comp[1], comp[2])
    
    # Generate pseudobulk
    pb_data <- generate_pseudobulk(seu_merged)
    
    # Run DESeq2
    deseq_results <- run_deseq2_analysis(pb_data$matrix, pb_data$metadata, comp_name)
    
    # Save results
    save_results_only(deseq_results, comp_name)
    
    # Store for summary
    all_results[[comp_name]] <- deseq_results
    
    cat("✓ Successfully completed analysis for", comp_name, "\n")
    
  }, error = function(e) {
    cat("✗ Error in analysis for", comp_name, ":", e$message, "\n")
  })
}

# Generate summary
if (length(all_results) > 0) {
  summary_df <- data.frame(
    Comparison = names(all_results),
    Total_Genes = sapply(all_results, function(x) nrow(x$results)),
    Significant_Genes = sapply(all_results, function(x) nrow(x$significant)),
    Upregulated = sapply(all_results, function(x) sum(x$significant$log2FoldChange > 0, na.rm = TRUE)),
    Downregulated = sapply(all_results, function(x) sum(x$significant$log2FoldChange < 0, na.rm = TRUE)),
    stringsAsFactors = FALSE
  )
  
  write.csv(summary_df, file.path(OUTPUT_DIR, "summary_statistics.csv"), row.names = FALSE)
  
  cat("\nANALYSIS SUMMARY:\n")
  print(summary_df)
}

cat("\nAnalysis completed! Check the", OUTPUT_DIR, "directory for results.\n")
