# =============================================================================
# Simple Visualizations for Pseudobulk Analysis Results
# =============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(RColorBrewer)
  library(pheatmap)
  library(gridExtra)
  library(cowplot)
  library(ggrepel)
  library(viridis)
  library(reshape2)
})

# Configuration
RESULTS_DIR <- "401_pseudobulk_results"
ALPHA_THRESHOLD <- 0.05

# =============================================================================
# Helper Functions
# =============================================================================

#' Create basic plots from CSV results
create_simple_plots <- function(comparison_name) {
  cat("Creating simple plots for", comparison_name, "\n")
  
  comp_dir <- file.path(RESULTS_DIR, comparison_name)
  
  # Load results
  results_df <- read.csv(file.path(comp_dir, paste0(comparison_name, "_all_results.csv")))
  sig_genes <- read.csv(file.path(comp_dir, paste0(comparison_name, "_significant_genes.csv")))
  
  # Extract condition codes from comparison name
  cond_codes <- strsplit(comparison_name, "_vs_")[[1]]
  cond_label <- paste0(cond_codes[1], " vs ", cond_codes[2])
  
  # =============================================================================
  # 1. Volcano Plot
  # =============================================================================
  volcano_data <- results_df |>
    mutate(
      sig = !is.na(padj) & padj <= ALPHA_THRESHOLD,
      direction = case_when(
        sig & log2FoldChange > 1 ~ "Upregulated",
        sig & log2FoldChange < -1 ~ "Downregulated",
        TRUE ~ "Not significant"
      )
    )
  
  volcano_plot <- ggplot(volcano_data, aes(x = log2FoldChange, y = -log10(padj))) +
    geom_point(aes(color = direction), alpha = 0.6, size = 1) +
    geom_vline(xintercept = c(-1, 1), linetype = "dashed", alpha = 0.7) +
    geom_hline(yintercept = -log10(ALPHA_THRESHOLD), linetype = "dashed", alpha = 0.7) +
    labs(
      title = paste("Volcano Plot -", comparison_name),
      subtitle = paste("DESeq2 shrunk LFC, FDR <", ALPHA_THRESHOLD),
      x = paste("log2 Fold Change (", cond_label, ")"),
      y = "-log10(FDR)",
      color = "Direction"
    ) +
    theme_bw(base_size = 12) +
    theme(legend.position = "top") +
    scale_color_manual(values = c("Upregulated" = "red", 
                                 "Downregulated" = "blue", 
                                 "Not significant" = "grey"))
  
  # =============================================================================
  # 2. Log2FC Distribution
  # =============================================================================
  lfc_hist <- ggplot(results_df, aes(x = log2FoldChange)) +
    geom_histogram(bins = 50, fill = "lightgreen", alpha = 0.7) +
    geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "red") +
    labs(
      title = paste("Log2 Fold Change Distribution -", comparison_name),
      x = paste("Log2 Fold Change (", cond_label, ")"),
      y = "Frequency"
    ) +
    theme_bw(base_size = 12)
  
  # =============================================================================
  # 3. P-value Histogram
  # =============================================================================
  pval_hist <- ggplot(results_df, aes(x = pvalue)) +
    geom_histogram(bins = 50, fill = "skyblue", alpha = 0.7) +
    labs(
      title = paste("P-value Distribution -", comparison_name),
      x = "P-value",
      y = "Frequency"
    ) +
    theme_bw(base_size = 12)
  
  # =============================================================================
  # 4. Base Mean vs Log2FC
  # =============================================================================
  base_mean_lfc <- ggplot(results_df, aes(x = log10(baseMean), y = log2FoldChange)) +
    geom_point(aes(color = -log10(padj)), alpha = 0.6, size = 1) +
    geom_hline(yintercept = c(-1, 1), linetype = "dashed", alpha = 0.7) +
    scale_color_gradient(low = "grey", high = "red") +
    labs(
      title = paste("Base Mean vs Log2FC -", comparison_name),
      x = "Log10(Base Mean)",
      y = paste("Log2 Fold Change (", cond_label, ")"),
      color = "-log10(FDR)"
    ) +
    theme_bw(base_size = 12)
  
  # =============================================================================
  # 5. Top Up/Down Regulated Genes Bar Plot
  # =============================================================================
  if (nrow(sig_genes) > 0) {
    top_up <- sig_genes |> 
      filter(log2FoldChange > 0) |> 
      arrange(desc(log2FoldChange)) |> 
      head(10)
    
    top_down <- sig_genes |> 
      filter(log2FoldChange < 0) |> 
      arrange(log2FoldChange) |> 
      head(10)
    
    if (nrow(top_up) > 0 || nrow(top_down) > 0) {
      top_genes_data <- rbind(
        data.frame(top_up, Direction = "Upregulated"),
        data.frame(top_down, Direction = "Downregulated")
      )
      
      top_genes_bar <- ggplot(top_genes_data, aes(x = reorder(gene, log2FoldChange), y = log2FoldChange, fill = Direction)) +
        geom_bar(stat = "identity") +
        coord_flip() +
        labs(
          title = paste("Top 10 Up/Down Regulated Genes -", comparison_name),
          x = "Gene",
          y = "Log2 Fold Change",
          fill = "Direction"
        ) +
        theme_bw(base_size = 12) +
        scale_fill_manual(values = c("Upregulated" = "red", "Downregulated" = "blue"))
    } else {
      top_genes_bar <- NULL
    }
  } else {
    top_genes_bar <- NULL
  }
  
  # =============================================================================
  # 6. Significance Summary
  # =============================================================================
  sig_summary <- results_df |>
    mutate(
      significance = case_when(
        is.na(padj) ~ "NA",
        padj <= ALPHA_THRESHOLD & log2FoldChange > 1 ~ "Upregulated",
        padj <= ALPHA_THRESHOLD & log2FoldChange < -1 ~ "Downregulated",
        padj <= ALPHA_THRESHOLD ~ "Significant (small effect)",
        TRUE ~ "Not significant"
      )
    ) |>
    count(significance) |>
    mutate(percentage = n / sum(n) * 100)
  
  sig_summary_plot <- ggplot(sig_summary, aes(x = significance, y = n, fill = significance)) +
    geom_bar(stat = "identity") +
    geom_text(aes(label = paste0(n, "\n(", round(percentage, 1), "%)")), 
              vjust = -0.5, size = 3) +
    labs(
      title = paste("Gene Count by Significance -", comparison_name),
      x = "Significance Category",
      y = "Number of Genes",
      fill = "Category"
    ) +
    theme_bw(base_size = 12) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          legend.position = "none") +
    scale_fill_brewer(palette = "Set2")
  
  # =============================================================================
  # 7. Enhanced Volcano Plot with Gene Labels
  # =============================================================================
  volcano_enhanced <- volcano_data |>
    mutate(
      label_genes = case_when(
        sig & abs(log2FoldChange) > 2 ~ gene,
        sig & padj < 0.001 ~ gene,
        TRUE ~ ""
      )
    )
  
  volcano_enhanced_plot <- ggplot(volcano_enhanced, aes(x = log2FoldChange, y = -log10(padj))) +
    geom_point(aes(color = direction), alpha = 0.6, size = 1) +
    geom_vline(xintercept = c(-1, 1), linetype = "dashed", alpha = 0.7) +
    geom_hline(yintercept = -log10(ALPHA_THRESHOLD), linetype = "dashed", alpha = 0.7) +
    geom_text_repel(aes(label = label_genes), 
                    size = 3, 
                    max.overlaps = 20,
                    box.padding = 0.5,
                    point.padding = 0.3) +
    labs(
      title = paste("Enhanced Volcano Plot -", comparison_name),
      subtitle = paste("DESeq2 shrunk LFC, FDR <", ALPHA_THRESHOLD, "- Top genes labeled"),
      x = paste("log2 Fold Change (", cond_label, ")"),
      y = "-log10(FDR)",
      color = "Direction"
    ) +
    theme_bw(base_size = 12) +
    theme(legend.position = "top") +
    scale_color_manual(values = c("Upregulated" = "red", 
                                 "Downregulated" = "blue", 
                                 "Not significant" = "grey"))
  
  # =============================================================================
  # 8. Effect Size vs Significance Scatter
  # =============================================================================
  effect_sig_plot <- ggplot(results_df, aes(x = abs(log2FoldChange), y = -log10(padj))) +
    geom_point(aes(color = padj <= ALPHA_THRESHOLD), alpha = 0.6, size = 1) +
    geom_vline(xintercept = 1, linetype = "dashed", alpha = 0.7) +
    geom_hline(yintercept = -log10(ALPHA_THRESHOLD), linetype = "dashed", alpha = 0.7) +
    labs(
      title = paste("Effect Size vs Significance -", comparison_name),
      x = "Absolute Log2 Fold Change",
      y = "-log10(FDR)",
      color = paste("FDR <", ALPHA_THRESHOLD)
    ) +
    theme_bw(base_size = 12) +
    scale_color_manual(values = c("TRUE" = "red", "FALSE" = "grey"))
  
  # =============================================================================
  # 9. Ranked Genes Plot
  # =============================================================================
  ranked_data <- results_df |>
    filter(!is.na(padj)) |>
    arrange(desc(abs(log2FoldChange))) |>
    mutate(rank = row_number())
  
  ranked_plot <- ggplot(ranked_data, aes(x = rank, y = log2FoldChange)) +
    geom_point(aes(color = padj <= ALPHA_THRESHOLD), alpha = 0.6, size = 1) +
    geom_hline(yintercept = c(-1, 1), linetype = "dashed", alpha = 0.7) +
    labs(
      title = paste("Ranked Genes by Effect Size -", comparison_name),
      x = "Rank (by absolute log2FC)",
      y = paste("Log2 Fold Change (", cond_label, ")"),
      color = paste("FDR <", ALPHA_THRESHOLD)
    ) +
    theme_bw(base_size = 12) +
    scale_color_manual(values = c("TRUE" = "red", "FALSE" = "grey"))
  
  # =============================================================================
  # 10. FDR vs P-value Comparison
  # =============================================================================
  fdr_pval_plot <- ggplot(results_df, aes(x = pvalue, y = padj)) +
    geom_point(alpha = 0.6, size = 1) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "red") +
    labs(
      title = paste("FDR vs P-value -", comparison_name),
      x = "P-value",
      y = "FDR (Adjusted P-value)"
    ) +
    theme_bw(base_size = 12)
  
  # =============================================================================
  # 11. Expression Level Distribution
  # =============================================================================
  expr_dist_plot <- ggplot(results_df, aes(x = log10(baseMean))) +
    geom_histogram(bins = 50, fill = "purple", alpha = 0.7) +
    labs(
      title = paste("Base Mean Expression Distribution -", comparison_name),
      x = "Log10(Base Mean)",
      y = "Frequency"
    ) +
    theme_bw(base_size = 12)
  
  # =============================================================================
  # 12. Multi-panel Summary Plot
  # =============================================================================
  # Create a 2x3 grid of key plots
  summary_grid <- plot_grid(
    volcano_plot + theme(legend.position = "none"),
    lfc_hist + theme(legend.position = "none"),
    pval_hist + theme(legend.position = "none"),
    base_mean_lfc + theme(legend.position = "none"),
    sig_summary_plot + theme(legend.position = "none"),
    effect_sig_plot + theme(legend.position = "none"),
    ncol = 3, nrow = 2,
    labels = c("A", "B", "C", "D", "E", "F"),
    label_size = 12
  )
  
  # Add main title
  summary_grid <- add_sub(summary_grid, 
                         paste("Summary Plots for", comparison_name), 
                         size = 14)
  
  # =============================================================================
  # Save Plots
  # =============================================================================
  plots_dir <- file.path(comp_dir, "plots")
  if (!dir.exists(plots_dir)) {
    dir.create(plots_dir, recursive = TRUE)
  }
  
  # Save individual plots
  ggsave(file.path(plots_dir, paste0(comparison_name, "_volcano.pdf")), 
         volcano_plot, width = 10, height = 8)
  
  ggsave(file.path(plots_dir, paste0(comparison_name, "_volcano_enhanced.pdf")), 
         volcano_enhanced_plot, width = 12, height = 8)
  
  ggsave(file.path(plots_dir, paste0(comparison_name, "_lfc_distribution.pdf")), 
         lfc_hist, width = 10, height = 8)
  
  ggsave(file.path(plots_dir, paste0(comparison_name, "_pvalue_histogram.pdf")), 
         pval_hist, width = 10, height = 8)
  
  ggsave(file.path(plots_dir, paste0(comparison_name, "_base_mean_lfc.pdf")), 
         base_mean_lfc, width = 10, height = 8)
  
  ggsave(file.path(plots_dir, paste0(comparison_name, "_significance_summary.pdf")), 
         sig_summary_plot, width = 10, height = 8)
  
  ggsave(file.path(plots_dir, paste0(comparison_name, "_effect_significance.pdf")), 
         effect_sig_plot, width = 10, height = 8)
  
  ggsave(file.path(plots_dir, paste0(comparison_name, "_ranked_genes.pdf")), 
         ranked_plot, width = 10, height = 8)
  
  ggsave(file.path(plots_dir, paste0(comparison_name, "_fdr_vs_pvalue.pdf")), 
         fdr_pval_plot, width = 10, height = 8)
  
  ggsave(file.path(plots_dir, paste0(comparison_name, "_expression_distribution.pdf")), 
         expr_dist_plot, width = 10, height = 8)
  
  ggsave(file.path(plots_dir, paste0(comparison_name, "_summary_grid.pdf")), 
         summary_grid, width = 15, height = 10)
  
  if (!is.null(top_genes_bar)) {
    ggsave(file.path(plots_dir, paste0(comparison_name, "_top_genes_barplot.pdf")), 
           top_genes_bar, width = 12, height = 8)
  }
  
  cat("✓ Plots saved for", comparison_name, "\n")
  
  return(list(
    volcano = volcano_plot,
    volcano_enhanced = volcano_enhanced_plot,
    lfc_hist = lfc_hist,
    pval_hist = pval_hist,
    base_mean_lfc = base_mean_lfc,
    sig_summary = sig_summary_plot,
    effect_sig = effect_sig_plot,
    ranked = ranked_plot,
    fdr_pval = fdr_pval_plot,
    expr_dist = expr_dist_plot,
    summary_grid = summary_grid,
    top_genes_bar = top_genes_bar,
    results_df = results_df,
    sig_genes = sig_genes
  ))
}

# =============================================================================
# Main Visualization Pipeline
# =============================================================================

cat("Creating simple visualizations for pseudobulk analysis results...\n")
cat(paste(rep("=", 60), collapse = ""), "\n")

# Get all comparison directories
comparison_dirs <- list.dirs(RESULTS_DIR, recursive = FALSE)
comparison_names <- basename(comparison_dirs)

# Filter out summary file
comparison_names <- comparison_names[comparison_names != "summary_statistics.csv"]

cat("Found", length(comparison_names), "comparisons to visualize:\n")
for (i in seq_along(comparison_names)) {
  cat("  ", i, ":", comparison_names[i], "\n")
}

# Create plots for each comparison
all_plots <- list()
for (comp_name in comparison_names) {
  cat("\n", paste(rep("-", 40), collapse = ""), "\n")
  cat("Processing:", comp_name, "\n")
  cat(paste(rep("-", 40), collapse = ""), "\n")
  
  tryCatch({
    plots <- create_simple_plots(comp_name)
    all_plots[[comp_name]] <- plots
    cat("✓ Successfully created plots for", comp_name, "\n")
  }, error = function(e) {
    cat("✗ Error creating plots for", comp_name, ":", e$message, "\n")
  })
}

# =============================================================================
# Cross-Comparison Analysis
# =============================================================================

if (length(all_plots) > 1) {
  cat("\n", paste(rep("=", 60), collapse = ""), "\n")
  cat("Creating cross-comparison analysis...\n")
  
  # Extract significant genes from each comparison
  sig_genes_list <- list()
  for (comp_name in names(all_plots)) {
    sig_genes_list[[comp_name]] <- all_plots[[comp_name]]$sig_genes$gene
  }
  
  # =============================================================================
  # 1. Gene Overlap Visualization
  # =============================================================================
  if (length(sig_genes_list) >= 2) {
    # Create overlap summary data
    overlap_summary <- data.frame()
    
    # Calculate overlaps
    for (i in 1:length(sig_genes_list)) {
      for (j in 1:length(sig_genes_list)) {
        if (i != j) {
          comp1 <- names(sig_genes_list)[i]
          comp2 <- names(sig_genes_list)[j]
          overlap_count <- length(intersect(sig_genes_list[[i]], sig_genes_list[[j]]))
          total1 <- length(sig_genes_list[[i]])
          total2 <- length(sig_genes_list[[j]])
          
          overlap_summary <- rbind(overlap_summary, data.frame(
            Comparison1 = comp1,
            Comparison2 = comp2,
            Overlap = overlap_count,
            Total1 = total1,
            Total2 = total2,
            Overlap_Percent1 = (overlap_count / total1) * 100,
            Overlap_Percent2 = (overlap_count / total2) * 100
          ))
        }
      }
    }
    
    # Create overlap bar plot
    overlap_plot <- ggplot(overlap_summary, aes(x = paste(Comparison1, "vs", Comparison2), y = Overlap)) +
      geom_bar(stat = "identity", fill = "steelblue", alpha = 0.7) +
      geom_text(aes(label = paste0(Overlap, "\n(", round(Overlap_Percent1, 1), "%)")), 
                vjust = -0.5, size = 3) +
      labs(
        title = "Gene Overlap Between Comparisons",
        subtitle = "Number and percentage of shared significant genes",
        x = "Comparison Pairs",
        y = "Number of Overlapping Genes"
      ) +
      theme_bw(base_size = 12) +
      theme(axis.text.x = element_text(angle = 45, hjust = 1))
    
    # Save overlap plot
    ggsave(file.path(RESULTS_DIR, "gene_overlap_plot.pdf"), 
           overlap_plot, width = 10, height = 8)
    
    # Save overlap summary
    write.csv(overlap_summary, 
              file.path(RESULTS_DIR, "gene_overlap_summary.csv"), 
              row.names = FALSE)
    
    cat("✓ Gene overlap visualization created\n")
  }
  
  # =============================================================================
  # 2. Cross-Comparison Heatmap
  # =============================================================================
  # Create overlap matrix
  overlap_matrix <- matrix(0, nrow = length(sig_genes_list), ncol = length(sig_genes_list))
  rownames(overlap_matrix) <- names(sig_genes_list)
  colnames(overlap_matrix) <- names(sig_genes_list)
  
  for (i in 1:length(sig_genes_list)) {
    for (j in 1:length(sig_genes_list)) {
      if (i == j) {
        overlap_matrix[i, j] <- length(sig_genes_list[[i]])
      } else {
        overlap_matrix[i, j] <- length(intersect(sig_genes_list[[i]], sig_genes_list[[j]]))
      }
    }
  }
  
  # Create heatmap
  overlap_heatmap <- pheatmap(
    overlap_matrix,
    display_numbers = TRUE,
    number_format = "%.0f",
    main = "Gene Overlap Between Comparisons",
    color = colorRampPalette(c("white", "blue"))(100),
    cluster_rows = FALSE,
    cluster_cols = FALSE
  )
  
  # Save heatmap
  pdf(file.path(RESULTS_DIR, "overlap_heatmap.pdf"), width = 8, height = 6)
  print(overlap_heatmap)
  dev.off()
  
  # =============================================================================
  # 3. Comparison of Effect Sizes
  # =============================================================================
  # Merge results from all comparisons
  all_results_combined <- data.frame()
  for (comp_name in names(all_plots)) {
    comp_results <- all_plots[[comp_name]]$results_df |>
      select(gene, log2FoldChange, padj) |>
      mutate(comparison = comp_name)
    all_results_combined <- rbind(all_results_combined, comp_results)
  }
  
  # Create effect size comparison plot
  effect_comparison <- ggplot(all_results_combined, aes(x = comparison, y = log2FoldChange, fill = comparison)) +
    geom_boxplot(alpha = 0.7) +
    geom_hline(yintercept = c(-1, 1), linetype = "dashed", alpha = 0.7) +
    labs(
      title = "Distribution of Log2 Fold Changes by Comparison",
      x = "Comparison",
      y = "Log2 Fold Change",
      fill = "Comparison"
    ) +
    theme_bw(base_size = 12) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          legend.position = "none") +
    scale_fill_brewer(palette = "Set2")
  
  ggsave(file.path(RESULTS_DIR, "effect_size_comparison.pdf"), 
         effect_comparison, width = 10, height = 8)
  
  # =============================================================================
  # 4. Shared Significant Genes Analysis
  # =============================================================================
  if (length(sig_genes_list) >= 2) {
    # Find shared genes
    shared_genes <- Reduce(intersect, sig_genes_list)
    
    if (length(shared_genes) > 0) {
      # Create shared genes summary
      shared_summary <- data.frame(
        Comparison = names(sig_genes_list),
        Total_Significant = sapply(sig_genes_list, length),
        Shared_Genes = length(shared_genes),
        stringsAsFactors = FALSE
      )
      
      shared_summary$Percentage_Shared <- (shared_summary$Shared_Genes / shared_summary$Total_Significant) * 100
      
      # Save shared genes
      write.csv(data.frame(gene = shared_genes), 
                file.path(RESULTS_DIR, "shared_significant_genes.csv"), 
                row.names = FALSE)
      
      write.csv(shared_summary, 
                file.path(RESULTS_DIR, "shared_genes_summary.csv"), 
                row.names = FALSE)
      
      cat("✓ Found", length(shared_genes), "genes significant in all comparisons\n")
    }
  }
  
  cat("✓ Cross-comparison analysis completed\n")
}

# =============================================================================
# Create Summary Plot
# =============================================================================

if (length(all_plots) > 0) {
  cat("\n", paste(rep("=", 60), collapse = ""), "\n")
  cat("Creating summary comparison plot...\n")
  
  # Load summary statistics
  summary_df <- read.csv(file.path(RESULTS_DIR, "summary_statistics.csv"))
  
  # Create summary bar plot
  summary_plot <- ggplot(summary_df, aes(x = Comparison, y = Significant_Genes, fill = Comparison)) +
    geom_bar(stat = "identity") +
    geom_text(aes(label = Significant_Genes), vjust = -0.5, size = 4) +
    labs(
      title = "Significant Genes by Comparison",
      x = "Comparison",
      y = "Number of Significant Genes",
      fill = "Comparison"
    ) +
    theme_bw(base_size = 12) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          legend.position = "none") +
    scale_fill_brewer(palette = "Set2")
  
  # Save summary plot
  ggsave(file.path(RESULTS_DIR, "summary_comparison.pdf"), 
         summary_plot, width = 10, height = 8)
  
  cat("✓ Summary plot saved\n")
}

cat("\n", paste(rep("=", 60), collapse = ""), "\n")
cat("ENHANCED VISUALIZATION SUMMARY\n")
cat(paste(rep("=", 60), collapse = ""), "\n")
cat("Created the following plots for each comparison:\n")
cat("  • Volcano plot - Effect size vs significance\n")
cat("  • Enhanced volcano plot - With gene labels\n")
cat("  • Log2FC distribution - Effect size distribution\n")
cat("  • P-value histogram - Statistical significance distribution\n")
cat("  • Base mean vs Log2FC - Expression level vs effect size\n")
cat("  • Significance summary - Gene count by category\n")
cat("  • Effect size vs significance - Alternative volcano view\n")
cat("  • Ranked genes plot - Genes ordered by effect size\n")
cat("  • FDR vs P-value comparison - Multiple testing assessment\n")
cat("  • Expression distribution - Base mean expression levels\n")
cat("  • Top genes bar plot - Top up/down regulated genes\n")
cat("  • Summary grid - Multi-panel overview\n")
cat("\nCross-comparison analysis:\n")
cat("  • Gene overlap plot - Between comparisons\n")
cat("  • Gene overlap heatmap - Between comparisons\n")
cat("  • Effect size comparison - Boxplots across comparisons\n")
cat("  • Shared significant genes - Common DE genes\n")
cat("  • Summary comparison plot - Overall statistics\n")
cat("\nAll plots saved in individual 'plots' folders within each comparison directory.\n")
cat("Cross-comparison plots and summaries saved in main results directory.\n")
cat(paste(rep("=", 60), collapse = ""), "\n")
cat("Enhanced visualization completed successfully!\n")
