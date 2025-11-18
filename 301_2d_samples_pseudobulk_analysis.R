#!/usr/bin/env Rscript

# =============================================================================
# Comprehensive Analysis for 2D Pseudobulk Results
# - Simple visualizations per comparison
# - Enrichment analysis (upregulated genes only)
# - Combined PCA across all conditions
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(ggplot2)
  library(stringr)
  library(cowplot)
  library(ggrepel)
  library(RColorBrewer)
  library(pheatmap)
  library(SingleCellExperiment)
  library(scater)
  library(Seurat)
})

# Optional packages for enrichment
has_clusterProfiler <- requireNamespace("clusterProfiler", quietly = TRUE)
has_orgdb_ns <- requireNamespace("org.Hs.eg.db", quietly = TRUE)
has_enrichplot <- requireNamespace("enrichplot", quietly = TRUE)
has_gprofiler <- requireNamespace("gprofiler2", quietly = TRUE)

use_orgdb <- FALSE
if (has_orgdb_ns) {
  use_orgdb <- isTRUE(tryCatch({
    suppressPackageStartupMessages(library(org.Hs.eg.db)); TRUE
  }, error = function(e) FALSE))
}

if (has_clusterProfiler && use_orgdb) {
  suppressPackageStartupMessages(library(clusterProfiler))
}
if (has_enrichplot) {
  suppressPackageStartupMessages(library(enrichplot))
}

# =============================================================================
# Configuration
# =============================================================================

RESULTS_ROOT <- "301_2d_samples_pseudobulk"
OUTPUT_ROOT <- RESULTS_ROOT
ALPHA_THRESHOLD <- 0.05
LFC_THRESHOLD <- 1

PCA_DATA_DIR <- "301_transfer_labels_2d_samples"
PCA_OUTPUT_DIR <- file.path(OUTPUT_ROOT, "pca_combined")

if (!dir.exists(PCA_OUTPUT_DIR)) dir.create(PCA_OUTPUT_DIR, recursive = TRUE)

# =============================================================================
# Helper Functions
# =============================================================================

safe_write_csv <- function(df, path) {
  tryCatch({
    readr::write_csv(df, path)
  }, error = function(e) {
    message(sprintf("Failed to write %s: %s", path, e$message))
  })
}

save_plot <- function(plot_obj, path, width = 10, height = 8) {
  tryCatch({
    ggplot2::ggsave(path, plot_obj, width = width, height = height)
  }, error = function(e) {
    message(sprintf("Failed to save plot %s: %s", path, e$message))
  })
}

sym_to_entrez <- function(symbols) {
  if (!use_orgdb) return(data.frame(SYMBOL = character(), ENTREZID = character()))
  mapped <- AnnotationDbi::select(org.Hs.eg.db, keys = symbols, keytype = "SYMBOL", columns = c("ENTREZID"))
  mapped <- mapped[!is.na(mapped$ENTREZID), , drop = FALSE]
  unique(mapped)
}

make_condition_code <- function(name) {
  paste0("C", toupper(gsub("[^A-Za-z0-9]", "", name)))
}

list_condition_dirs <- function(data_dir) {
  entries <- list.files(data_dir, full.names = TRUE, recursive = FALSE)
  dirs <- entries[file.info(entries)$isdir]
  sort(basename(dirs))
}

# =============================================================================
# Visualization Utilities
# =============================================================================

create_simple_plots <- function(comparison_name, results_df, output_dir) {
  cat("Creating simple plots for", comparison_name, "\n")

  if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

  volcano_data <- results_df |>
    mutate(
      padj = ifelse(is.na(padj), NA, padj),
      sig = !is.na(padj) & padj <= ALPHA_THRESHOLD,
      direction = case_when(
        sig & log2FoldChange >= LFC_THRESHOLD ~ "Upregulated",
        sig & log2FoldChange <= -LFC_THRESHOLD ~ "Downregulated",
        TRUE ~ "Not significant"
      )
    )

  cond_codes <- strsplit(comparison_name, "_vs_")[[1]]
  cond_label <- paste0(cond_codes[1], " vs ", cond_codes[2])

  volcano_plot <- ggplot(volcano_data, aes(x = log2FoldChange, y = -log10(padj))) +
    geom_point(aes(color = direction), alpha = 0.6, size = 1) +
    geom_vline(xintercept = c(-LFC_THRESHOLD, LFC_THRESHOLD), linetype = "dashed", alpha = 0.7) +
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
    scale_color_manual(values = c("Upregulated" = "red", "Downregulated" = "blue", "Not significant" = "grey"))

  volcano_enhanced <- volcano_data |>
    mutate(
      label_genes = case_when(
        sig & log2FoldChange >= (LFC_THRESHOLD + 1) ~ gene,
        sig & padj < 0.001 ~ gene,
        TRUE ~ ""
      )
    )

  volcano_enhanced_plot <- ggplot(volcano_enhanced, aes(x = log2FoldChange, y = -log10(padj))) +
    geom_point(aes(color = direction), alpha = 0.6, size = 1) +
    geom_vline(xintercept = c(-LFC_THRESHOLD, LFC_THRESHOLD), linetype = "dashed", alpha = 0.7) +
    geom_hline(yintercept = -log10(ALPHA_THRESHOLD), linetype = "dashed", alpha = 0.7) +
    geom_text_repel(aes(label = label_genes), size = 3, max.overlaps = 20, box.padding = 0.5, point.padding = 0.3) +
    labs(
      title = paste("Enhanced Volcano Plot -", comparison_name),
      subtitle = paste("DESeq2 shrunk LFC, FDR <", ALPHA_THRESHOLD, "- Top genes labeled"),
      x = paste("log2 Fold Change (", cond_label, ")"),
      y = "-log10(FDR)",
      color = "Direction"
    ) +
    theme_bw(base_size = 12) +
    theme(legend.position = "top") +
    scale_color_manual(values = c("Upregulated" = "red", "Downregulated" = "blue", "Not significant" = "grey"))

  lfc_hist <- ggplot(results_df, aes(x = log2FoldChange)) +
    geom_histogram(bins = 50, fill = "lightgreen", alpha = 0.7) +
    geom_vline(xintercept = c(-LFC_THRESHOLD, LFC_THRESHOLD), linetype = "dashed", color = "red") +
    labs(
      title = paste("Log2 Fold Change Distribution -", comparison_name),
      x = paste("Log2 Fold Change (", cond_label, ")"),
      y = "Frequency"
    ) +
    theme_bw(base_size = 12)

  pval_hist <- ggplot(results_df, aes(x = pvalue)) +
    geom_histogram(bins = 50, fill = "skyblue", alpha = 0.7) +
    labs(
      title = paste("P-value Distribution -", comparison_name),
      x = "P-value",
      y = "Frequency"
    ) +
    theme_bw(base_size = 12)

  base_mean_lfc <- ggplot(results_df, aes(x = log10(baseMean + 1), y = log2FoldChange)) +
    geom_point(aes(color = -log10(padj)), alpha = 0.6, size = 1) +
    geom_hline(yintercept = c(-LFC_THRESHOLD, LFC_THRESHOLD), linetype = "dashed", alpha = 0.7) +
    scale_color_gradient(low = "grey", high = "red") +
    labs(
      title = paste("Base Mean vs Log2FC -", comparison_name),
      x = "Log10(Base Mean + 1)",
      y = paste("Log2 Fold Change (", cond_label, ")"),
      color = "-log10(FDR)"
    ) +
    theme_bw(base_size = 12)

  sig_summary <- results_df |>
    mutate(
      significance = case_when(
        is.na(padj) ~ "NA",
        padj <= ALPHA_THRESHOLD & log2FoldChange >= LFC_THRESHOLD ~ "Upregulated",
        padj <= ALPHA_THRESHOLD & log2FoldChange <= -LFC_THRESHOLD ~ "Downregulated",
        padj <= ALPHA_THRESHOLD ~ "Significant (small effect)",
        TRUE ~ "Not significant"
      )
    ) |>
    dplyr::count(significance) |>
    mutate(percentage = n / sum(n) * 100)

  sig_summary_plot <- ggplot(sig_summary, aes(x = significance, y = n, fill = significance)) +
    geom_bar(stat = "identity") +
    geom_text(aes(label = paste0(n, "\n(", round(percentage, 1), "%)")), vjust = -0.5, size = 3) +
    labs(
      title = paste("Gene Count by Significance -", comparison_name),
      x = "Significance Category",
      y = "Number of Genes",
      fill = "Category"
    ) +
    theme_bw(base_size = 12) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none") +
    scale_fill_brewer(palette = "Set2")

  plots_list <- list(
    volcano = volcano_plot,
    volcano_enhanced = volcano_enhanced_plot,
    lfc_distribution = lfc_hist,
    pvalue_histogram = pval_hist,
    base_mean_vs_lfc = base_mean_lfc,
    significance_summary = sig_summary_plot
  )

  save_plot(volcano_plot, file.path(output_dir, paste0(comparison_name, "_volcano.pdf")))
  save_plot(volcano_enhanced_plot, file.path(output_dir, paste0(comparison_name, "_volcano_enhanced.pdf")), width = 12)
  save_plot(lfc_hist, file.path(output_dir, paste0(comparison_name, "_lfc_distribution.pdf")))
  save_plot(pval_hist, file.path(output_dir, paste0(comparison_name, "_pvalue_histogram.pdf")))
  save_plot(base_mean_lfc, file.path(output_dir, paste0(comparison_name, "_base_mean_lfc.pdf")))
  save_plot(sig_summary_plot, file.path(output_dir, paste0(comparison_name, "_significance_summary.pdf")))

  plots_list
}

# =============================================================================
# Additional Expression Visualizations (Heatmaps, Density)
# =============================================================================

plot_topgene_heatmap <- function(comparison_name,
                                 results_df,
                                 n_top = 50,
                                 results_root = RESULTS_ROOT) {
  cat("Creating top-gene heatmap for", comparison_name, "\n")

  comp_dir <- file.path(results_root, comparison_name)
  dds_path <- file.path(comp_dir, paste0(comparison_name, "_deseq2_object.RDS"))

  if (!file.exists(dds_path)) {
    message("  No DESeq2 object found for ", comparison_name, " at ", dds_path)
    return(NULL)
  }

  res_ordered <- results_df |>
    dplyr::filter(!is.na(padj)) |>
    dplyr::arrange(padj, dplyr::desc(abs(log2FoldChange)))

  if (nrow(res_ordered) == 0) {
    message("  No DE rows available for heatmap in ", comparison_name)
    return(NULL)
  }

  top_genes <- unique(res_ordered$gene)[1:min(n_top, nrow(res_ordered))]
  top_genes <- top_genes[!is.na(top_genes)]

  if (length(top_genes) < 2) {
    message("  Not enough top genes for heatmap in ", comparison_name)
    return(NULL)
  }

  dds <- readRDS(dds_path)
  vsd <- DESeq2::vst(dds, blind = TRUE)

  top_genes <- intersect(top_genes, rownames(vsd))
  if (length(top_genes) < 2) {
    message("  Top genes not found in DESeq2 object for ", comparison_name)
    return(NULL)
  }

  mat <- assay(vsd)[top_genes, , drop = FALSE]
  mat_z <- t(scale(t(mat)))

  cd <- as.data.frame(colData(vsd))
  annotation_col <- NULL
  if ("cond_code" %in% colnames(cd)) {
    annotation_col <- cd["cond_code", drop = FALSE]
  }

  heatmap_dir <- file.path(comp_dir, "plots")
  if (!dir.exists(heatmap_dir)) dir.create(heatmap_dir, recursive = TRUE)

  pdf(file.path(heatmap_dir, paste0(comparison_name, "_topgenes_heatmap.pdf")),
      width = 8, height = 10)
  pheatmap::pheatmap(
    mat_z,
    annotation_col = annotation_col,
    clustering_distance_rows = "correlation",
    clustering_distance_cols = "correlation",
    clustering_method = "complete",
    show_rownames = TRUE,
    show_colnames = TRUE,
    fontsize_row = 6,
    main = paste0("Top ", length(top_genes), " DE genes - ", comparison_name)
  )
  dev.off()

  invisible(mat_z)
}

plot_condition_mean_heatmap <- function(comparison_name,
                                        results_df,
                                        n_top = 50,
                                        results_root = RESULTS_ROOT) {
  cat("Creating condition-mean heatmap for", comparison_name, "\n")

  comp_dir <- file.path(results_root, comparison_name)
  dds_path <- file.path(comp_dir, paste0(comparison_name, "_deseq2_object.RDS"))
  if (!file.exists(dds_path)) {
    message("  No DESeq2 object found for ", comparison_name)
    return(NULL)
  }

  res_ordered <- results_df |>
    dplyr::filter(!is.na(padj)) |>
    dplyr::arrange(padj, dplyr::desc(abs(log2FoldChange)))

  if (nrow(res_ordered) == 0) {
    message("  No DE rows available for condition-mean heatmap in ", comparison_name)
    return(NULL)
  }

  top_genes <- unique(res_ordered$gene)[1:min(n_top, nrow(res_ordered))]
  top_genes <- top_genes[!is.na(top_genes)]

  dds <- readRDS(dds_path)
  vsd <- DESeq2::vst(dds, blind = TRUE)

  top_genes <- intersect(top_genes, rownames(vsd))
  if (length(top_genes) < 2) {
    message("  Top genes not found in DESeq2 object for ", comparison_name)
    return(NULL)
  }

  mat <- assay(vsd)[top_genes, , drop = FALSE]
  cd <- as.data.frame(colData(vsd))

  cond_col <- if ("cond_code" %in% names(cd)) "cond_code" else colnames(cd)[1]

  cond_indices <- split(seq_len(ncol(mat)), cd[[cond_col]])
  cond_means <- sapply(cond_indices, function(idx) {
    rowMeans(mat[, idx, drop = FALSE])
  })

  cond_means_z <- t(scale(t(cond_means)))

  heatmap_dir <- file.path(comp_dir, "plots")
  if (!dir.exists(heatmap_dir)) dir.create(heatmap_dir, recursive = TRUE)

  pdf(file.path(heatmap_dir, paste0(comparison_name, "_topgenes_condition_means_heatmap.pdf")),
      width = 6, height = 8)
  pheatmap::pheatmap(
    cond_means_z,
    clustering_distance_rows = "correlation",
    clustering_distance_cols = "correlation",
    show_rownames = TRUE,
    show_colnames = TRUE,
    fontsize_row = 6,
    main = paste0("Top ", length(top_genes), " DE genes – condition means\n", comparison_name)
  )
  dev.off()

  invisible(cond_means_z)
}

plot_lfc_density <- function(comparison_name, results_df, output_dir) {
  cat("Creating LFC density plot for", comparison_name, "\n")

  if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

  df <- results_df |>
    dplyr::filter(!is.na(baseMean), baseMean > 0, !is.na(log2FoldChange))

  if (nrow(df) == 0) {
    message("  No usable rows for LFC density in ", comparison_name)
    return(NULL)
  }

  p <- ggplot(df, aes(x = log10(baseMean + 1), y = log2FoldChange)) +
    stat_bin2d(bins = 60) +
    scale_fill_viridis_c(option = "C") +
    geom_hline(yintercept = c(-1, 1), linetype = "dashed", color = "white", alpha = 0.7) +
    labs(
      title = paste("LFC vs expression density -", comparison_name),
      x = "log10(baseMean + 1)",
      y = "log2 Fold Change",
      fill = "Count"
    ) +
    theme_bw(base_size = 12)

  ggsave(file.path(output_dir, paste0(comparison_name, "_lfc_density_hexbin.pdf")),
         p, width = 8, height = 6)

  invisible(p)
}

# =============================================================================
# Enrichment Analysis for Upregulated Genes
# =============================================================================

run_enrichment_upregulated <- function(comparison_name, results_df, output_dir) {
  if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

  up_genes <- results_df |>
    filter(!is.na(padj), padj < ALPHA_THRESHOLD, !is.na(log2FoldChange), log2FoldChange >= LFC_THRESHOLD)

  if (nrow(up_genes) == 0) {
    message(sprintf("No upregulated genes found for %s", comparison_name))
    return(NULL)
  }

  safe_write_csv(up_genes, file.path(output_dir, paste0(comparison_name, "_upregulated_genes.csv")))

  gene_symbols <- unique(up_genes$gene)
  mapped <- sym_to_entrez(gene_symbols)
  entrez_ids <- unique(mapped$ENTREZID)

  enrichment_results <- list()

  if (length(entrez_ids) >= 5 && has_clusterProfiler && use_orgdb) {
    for (ont in c("BP", "CC", "MF")) {
      ego <- tryCatch({
        clusterProfiler::enrichGO(
          gene = entrez_ids,
          OrgDb = org.Hs.eg.db,
          keyType = "ENTREZID",
          ont = ont,
          pAdjustMethod = "BH",
          pvalueCutoff = 0.05,
          qvalueCutoff = 0.2,
          readable = TRUE
        )
      }, error = function(e) NULL)

      if (!is.null(ego) && nrow(as.data.frame(ego)) > 0) {
        go_df <- as.data.frame(ego)
        safe_write_csv(go_df, file.path(output_dir, sprintf("%s_GO_%s.csv", comparison_name, ont)))
        enrichment_results[[paste0("GO_", ont)]] <- go_df

        if (has_enrichplot) {
          save_plot(enrichplot::barplot(ego, showCategory = 20) + ggtitle(sprintf("GO %s - %s (Upregulated)", ont, comparison_name)),
                    file.path(output_dir, sprintf("%s_GO_%s_barplot.pdf", comparison_name, ont)))
          save_plot(enrichplot::dotplot(ego, showCategory = 20) + ggtitle(sprintf("GO %s Dotplot - %s (Upregulated)", ont, comparison_name)),
                    file.path(output_dir, sprintf("%s_GO_%s_dotplot.pdf", comparison_name, ont)))
        }
      }
    }

    ekegg <- tryCatch({
      clusterProfiler::enrichKEGG(gene = entrez_ids, organism = "hsa", pvalueCutoff = 0.05)
    }, error = function(e) NULL)

    if (!is.null(ekegg) && nrow(as.data.frame(ekegg)) > 0) {
      kegg_df <- as.data.frame(ekegg)
      safe_write_csv(kegg_df, file.path(output_dir, paste0(comparison_name, "_KEGG.csv")))
      enrichment_results[["KEGG"]] <- kegg_df

      if (has_enrichplot) {
        save_plot(enrichplot::barplot(ekegg, showCategory = 20) + ggtitle(sprintf("KEGG - %s (Upregulated)", comparison_name)),
                  file.path(output_dir, paste0(comparison_name, "_KEGG_barplot.pdf")))
        save_plot(enrichplot::dotplot(ekegg, showCategory = 20) + ggtitle(sprintf("KEGG Dotplot - %s (Upregulated)", comparison_name)),
                  file.path(output_dir, paste0(comparison_name, "_KEGG_dotplot.pdf")))
      }
    }
  } else if (has_gprofiler) {
    gost_res <- tryCatch({
      gprofiler2::gost(query = gene_symbols, organism = "hsapiens", sources = c("GO:BP", "GO:CC", "GO:MF"),
                       as_short_link = FALSE, significant = TRUE)
    }, error = function(e) NULL)

    if (!is.null(gost_res) && !is.null(gost_res$result)) {
      go_map <- list(BP = "GO:BP", CC = "GO:CC", MF = "GO:MF")
      for (ont in names(go_map)) {
        df <- gost_res$result %>% filter(source == go_map[[ont]])
        if (nrow(df) > 0) {
          if ("intersection" %in% names(df)) {
            df$genes <- gsub("\\s+", "", df$intersection)
            df$gene_count <- ifelse(nzchar(df$genes), lengths(strsplit(df$genes, ",")), 0)
          }
          safe_write_csv(df, file.path(output_dir, sprintf("%s_GO_%s_gprofiler.csv", comparison_name, ont)))
          enrichment_results[[paste0("GO_", ont)]] <- df

          df_top <- df %>% arrange(p_value) %>% head(20) %>%
            mutate(term_name = factor(term_name, levels = rev(unique(term_name))))

          if (nrow(df_top) > 0) {
            p_bar <- ggplot(df_top, aes(x = term_name, y = -log10(p_value))) +
              geom_col(fill = "steelblue") + coord_flip() +
              labs(title = sprintf("GO %s (g:Profiler) - %s (Upregulated)", ont, comparison_name),
                   x = "Term", y = "-log10(p-value)") +
              theme_bw(base_size = 11)

            p_dot <- ggplot(df_top, aes(x = -log10(p_value), y = term_name, size = intersection_size)) +
              geom_point(alpha = 0.7, color = "steelblue") +
              labs(title = sprintf("GO %s (g:Profiler) - %s (Upregulated)", ont, comparison_name),
                   x = "-log10(p-value)", y = "Term", size = "Gene Count") +
              theme_bw(base_size = 11)

            save_plot(p_bar, file.path(output_dir, sprintf("%s_GO_%s_gprofiler_barplot.pdf", comparison_name, ont)))
            save_plot(p_dot, file.path(output_dir, sprintf("%s_GO_%s_gprofiler_dotplot.pdf", comparison_name, ont)))
          }
        }
      }
    }
  } else {
    message(sprintf("Enrichment unavailable for %s (missing clusterProfiler/org.Hs.eg.db and gprofiler2)", comparison_name))
  }

  enrichment_results
}

# =============================================================================
# Combined PCA Analysis
# =============================================================================

run_combined_pca <- function() {
  cat("\n=== Combined PCA for 2D samples ===\n")

  conditions <- list_condition_dirs(PCA_DATA_DIR)
  if (length(conditions) == 0) {
    stop("No condition directories found in 301_transfer_labels_2d_samples")
  }

  seu_list <- list()
  for (cond in conditions) {
    rds_files <- list.files(file.path(PCA_DATA_DIR, cond), pattern = "\\.rds$", full.names = TRUE, ignore.case = TRUE)
    if (length(rds_files) == 0) {
      warning("No RDS found for ", cond, ". Skipping.")
      next
    }

    seu <- readRDS(rds_files[1])
    if (!inherits(seu, "Seurat")) {
      warning("File for ", cond, " is not a Seurat object. Skipping.")
      next
    }

    DefaultAssay(seu) <- "RNA"
    cond_code <- make_condition_code(cond)
    seu$condition <- cond
    seu$cond_code <- cond_code
    if (!"cluster_id" %in% colnames(seu@meta.data)) {
      seu$cluster_id <- as.character(Idents(seu))
    }

    seu_list[[cond]] <- seu
  }

  if (length(seu_list) < 2) {
    stop("Need at least two Seurat objects for combined PCA")
  }

  cat("Merging", length(seu_list), "conditions for PCA...\n")
  seu_merged <- Reduce(function(x, y) merge(x, y, add.cell.ids = c(x$condition[1], y$condition[1]), project = "Combined_2D_samples"), seu_list)

  DefaultAssay(seu_merged) <- "RNA"

  pb <- AggregateExpression(
    seu_merged,
    assays = "RNA",
    slot = "counts",
    group.by = "cond_code",
    return.seurat = FALSE
  )

  mat <- pb$RNA

  samp <- data.frame(sample = colnames(mat))
  samp$cond_code <- factor(colnames(mat), levels = sort(unique(colnames(mat))))

  cat("Sample counts per condition:\n")
  print(table(samp$cond_code))

  log_mat <- log2(mat + 1)
  gene_var <- apply(log_mat, 1, stats::var)
  log_mat <- log_mat[gene_var > 0, , drop = FALSE]
  if (nrow(log_mat) < 2) {
    stop("Not enough variable genes for PCA")
  }
  pca <- prcomp(t(log_mat), center = TRUE, scale. = TRUE)

  pca_data <- pca$x
  percent_var <- (pca$sdev^2 / sum(pca$sdev^2)) * 100
  colnames(pca_data) <- paste0("PC", seq_len(ncol(pca_data)))
  pca_df <- data.frame(
    sample = samp$sample,
    condition = samp$cond_code,
    pca_data
  )

  pc1_label <- if (!is.null(percent_var)) paste0("PC1 (", round(percent_var[1], 1), "% variance)") else "PC1"
  pc2_label <- if (!is.null(percent_var)) paste0("PC2 (", round(percent_var[2], 1), "% variance)") else "PC2"
  pc3_label <- if (!is.null(percent_var)) paste0("PC3 (", round(percent_var[3], 1), "% variance)") else "PC3"

  pca_plot <- ggplot(pca_df, aes(x = PC1, y = PC2, color = condition)) +
    geom_point(size = 4, alpha = 0.9) +
    ggrepel::geom_text_repel(aes(label = sample), size = 3, show.legend = FALSE) +
    labs(
      title = "Combined PCA - 2D Samples",
      subtitle = "Pseudobulk aggregated by condition",
      x = pc1_label,
      y = pc2_label,
      color = "Condition"
    ) +
    theme_bw(base_size = 12) +
    theme(legend.position = "right") +
    scale_color_brewer(palette = "Set2")

  pca_pc1_pc3 <- ggplot(pca_df, aes(x = PC1, y = PC3, color = condition)) +
    geom_point(size = 4, alpha = 0.9) +
    ggrepel::geom_text_repel(aes(label = sample), size = 3, show.legend = FALSE) +
    labs(
      title = "PCA (PC1 vs PC3) - 2D Samples",
      x = pc1_label,
      y = pc3_label,
      color = "Condition"
    ) +
    theme_bw(base_size = 12) +
    theme(legend.position = "right") +
    scale_color_brewer(palette = "Set2")

  variance_data <- data.frame(
    PC = seq_along(percent_var),
    Variance = percent_var
  )

  variance_plot <- ggplot(variance_data, aes(x = PC, y = Variance)) +
    geom_bar(stat = "identity", fill = "steelblue", alpha = 0.7) +
    geom_text(aes(label = round(Variance, 1)), vjust = -0.5, size = 3) +
    labs(
      title = "Variance Explained by Principal Components",
      x = "Principal Component",
      y = "Variance Explained (%)"
    ) +
    theme_bw(base_size = 12) +
    scale_x_continuous(breaks = variance_data$PC)

  save_plot(pca_plot, file.path(PCA_OUTPUT_DIR, "pca_pc1_pc2.pdf"), width = 10, height = 8)
  save_plot(pca_pc1_pc3, file.path(PCA_OUTPUT_DIR, "pca_pc1_pc3.pdf"), width = 10, height = 8)
  save_plot(variance_plot, file.path(PCA_OUTPUT_DIR, "pca_variance_explained.pdf"), width = 8, height = 6)

  safe_write_csv(pca_df, file.path(PCA_OUTPUT_DIR, "pca_coordinates.csv"))
  safe_write_csv(variance_data, file.path(PCA_OUTPUT_DIR, "pca_variance.csv"))

  cat("PCA outputs saved to", PCA_OUTPUT_DIR, "\n")
  list(pca_df = pca_df, variance = variance_data)
}

# =============================================================================
# Main Analysis
# =============================================================================

cat("Starting analysis for 2D pseudobulk results...\n")

comparison_dirs <- list.dirs(RESULTS_ROOT, recursive = FALSE, full.names = TRUE)
comparison_dirs <- comparison_dirs[grepl("_vs_", basename(comparison_dirs))]

if (length(comparison_dirs) == 0) {
  stop("No comparison directories found in 301_2d_samples_pseudobulk")
}

cat(sprintf("Found %d comparisons:\n", length(comparison_dirs)))
for (cmp_dir in comparison_dirs) {
  cat("  -", basename(cmp_dir), "\n")
}

summary_stats <- read.csv(file.path(RESULTS_ROOT, "summary_statistics.csv"))

analysis_results <- list()

for (cmp_dir in comparison_dirs) {
  cmp_name <- basename(cmp_dir)
  cat("\n=== Processing", cmp_name, "===\n")

  results_file <- file.path(cmp_dir, paste0(cmp_name, "_all_results.csv"))
  if (!file.exists(results_file)) {
    message("Missing results file for ", cmp_name, ". Skipping.")
    next
  }

  res <- suppressMessages(readr::read_csv(results_file, show_col_types = FALSE))

  gene_col <- NULL
  for (cand in c("gene", "Gene", "symbol", "SYMBOL", "rownames", "row", "id")) {
    if (cand %in% names(res)) { gene_col <- cand; break }
  }
  if (is.null(gene_col)) gene_col <- names(res)[1]
  names(res)[names(res) == gene_col] <- "gene"
  res$gene <- as.character(res$gene)
  res <- res[!is.na(res$gene) & nzchar(res$gene), ]

  comparison_output <- file.path(cmp_dir, "plots")
  plots <- create_simple_plots(cmp_name, res, comparison_output)

  # Additional expression visualizations
  plot_topgene_heatmap(cmp_name, res)
  plot_condition_mean_heatmap(cmp_name, res)
  plot_lfc_density(cmp_name, res, comparison_output)

  enrichment_dir <- file.path(cmp_dir, "enrichment_upregulated")
  enrichment <- run_enrichment_upregulated(cmp_name, res, enrichment_dir)

  analysis_results[[cmp_name]] <- list(
    plots = plots,
    enrichment = enrichment,
    n_up = sum(!is.na(res$padj) & res$padj < ALPHA_THRESHOLD & res$log2FoldChange >= LFC_THRESHOLD)
  )
}

cat("\n=== Running combined PCA ===\n")
pca_results <- run_combined_pca()

cat("\n=== SUMMARY ===\n")
cat("Comparisons processed:", length(analysis_results), "\n")
cat("Upregulated gene counts (padj <", ALPHA_THRESHOLD, ", log2FC >=", LFC_THRESHOLD, "):\n")
for (cmp in names(analysis_results)) {
  cat(sprintf("  %s: %d\n", cmp, analysis_results[[cmp]]$n_up))
}

if (!is.null(pca_results)) {
  cat("\nPCA samples per condition:\n")
  print(table(pca_results$pca_df$condition))
}

cat("\nAnalysis complete. Outputs saved in", OUTPUT_ROOT, "\n")
