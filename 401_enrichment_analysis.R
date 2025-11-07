# =============================================================================
# Functional Enrichment Analysis for DEGs (GO, KEGG, GSEA)
# - Reads DESeq2 results per comparison from 401_pseudobulk_results
# - Runs: GO BP/CC/MF, KEGG, Hallmark GSEA
# - Saves: CSVs and PDF plots per comparison
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(ggplot2)
  library(stringr)
})

# Try loading Bioconductor-based stack; fall back to gprofiler2/fgsea if missing
has_clusterProfiler <- requireNamespace("clusterProfiler", quietly = TRUE)
has_orgdb_ns <- requireNamespace("org.Hs.eg.db", quietly = TRUE)
has_enrichplot <- requireNamespace("enrichplot", quietly = TRUE)
has_gprofiler <- requireNamespace("gprofiler2", quietly = TRUE)

use_orgdb <- FALSE
if (has_orgdb_ns) {
  # Attempt to attach org.Hs.eg.db to create the OrgDb object
  use_orgdb <- isTRUE(tryCatch({
    suppressPackageStartupMessages(library(org.Hs.eg.db)); TRUE
  }, error = function(e) FALSE))
}

if (has_clusterProfiler && use_orgdb) {
  suppressPackageStartupMessages({
    library(clusterProfiler)
  })
}
if (has_enrichplot) {
  suppressPackageStartupMessages(library(enrichplot))
}

RESULTS_ROOT <- "401_pseudobulk_results"
OUT_DIR <- file.path(RESULTS_ROOT, "enrichment")
if (!dir.exists(OUT_DIR)) dir.create(OUT_DIR, recursive = TRUE)

# -----------------------------------------------------------------------------
# Helpers
# -----------------------------------------------------------------------------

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

# -----------------------------------------------------------------------------
# Discover comparisons
# -----------------------------------------------------------------------------

comparison_dirs <- list.dirs(RESULTS_ROOT, recursive = FALSE, full.names = TRUE)
comparison_dirs <- comparison_dirs[grepl("_vs_", basename(comparison_dirs))]

if (length(comparison_dirs) == 0) {
  stop("No comparison directories found in 401_pseudobulk_results. Expected structure: <RESULTS_ROOT>/<CMP>/<CMP>_all_results.csv")
}

cat(sprintf("Found %d comparisons.\n", length(comparison_dirs)))

# Load MSigDB Hallmark for human
# Hallmark GSEA skipped per user request

for (cmp_dir in comparison_dirs) {
  cmp_name <- basename(cmp_dir) # e.g., C21_vs_C31
  cat(sprintf("\n=== Processing %s ===\n", cmp_name))

  in_csv <- file.path(cmp_dir, paste0(cmp_name, "_all_results.csv"))
  if (!file.exists(in_csv)) {
    message(sprintf("Missing results file: %s. Skipping.", in_csv))
    next
  }

  cmp_out <- file.path(OUT_DIR, cmp_name)
  if (!dir.exists(cmp_out)) dir.create(cmp_out, recursive = TRUE)

  # ---------------------------------------------------------------------------
  # Load results and define DEGs and ranked list
  # ---------------------------------------------------------------------------
  res <- suppressMessages(readr::read_csv(in_csv, show_col_types = FALSE))
  # Expect columns: gene (or rownames), log2FoldChange, padj, pvalue, baseMean
  # Try to infer gene column
  gene_col <- NULL
  for (cand in c("gene", "Gene", "symbol", "SYMBOL", "rownames", "row", "id")) {
    if (cand %in% names(res)) { gene_col <- cand; break }
  }
  if (is.null(gene_col)) {
    # If first column seems like gene names
    gene_col <- names(res)[1]
  }
  names(res)[names(res) == gene_col] <- "gene"

  # Clean gene symbols
  res$gene <- as.character(res$gene)
  res <- res[!is.na(res$gene) & nzchar(res$gene), ]

  # Determine DEGs for each condition separately
  if (!"padj" %in% names(res) || !"log2FoldChange" %in% names(res)) {
    message(sprintf("Result missing padj/log2FoldChange in %s. Skipping.", cmp_name))
    next
  }
  
  # Extract condition names from comparison (e.g., C21_vs_C31 -> C21, C31)
  conditions <- strsplit(cmp_name, "_vs_")[[1]]
  if (length(conditions) != 2) {
    message(sprintf("Cannot parse condition names from %s. Skipping.", cmp_name))
    next
  }
  cond1 <- conditions[1]  # e.g., C21
  cond2 <- conditions[2]  # e.g., C31
  
  # Define DEGs for each condition (upregulated genes only)
  degs_cond1 <- res %>% filter(!is.na(padj), padj < 0.1, !is.na(log2FoldChange), log2FoldChange >= 1)
  degs_cond2 <- res %>% filter(!is.na(padj), padj < 0.1, !is.na(log2FoldChange), log2FoldChange <= -1)
  
  # Ranked list for GSEA (named numeric vector: ranks named by gene symbol)
  ranked <- res %>% filter(!is.na(log2FoldChange)) %>% arrange(desc(log2FoldChange))
  # Use stat of interest for rank; here use log2FoldChange directly
  ranks <- ranked$log2FoldChange
  names(ranks) <- ranked$gene
  # Drop duplicates for GSEA
  ranks <- tapply(ranks, names(ranks), function(x) x[1])
  ranks <- sort(unlist(ranks), decreasing = TRUE)

  # ---------------------------------------------------------------------------
  # Run enrichment analysis for each condition separately
  # ---------------------------------------------------------------------------
  
  # Function to run enrichment analysis for a given DEG set
  run_enrichment_analysis <- function(degs, condition_name, output_suffix) {
    if (nrow(degs) == 0) {
      message(sprintf("No DEGs found for %s in %s", condition_name, cmp_name))
      return()
    }
    
    # Create output directory for this condition
    cond_out <- file.path(cmp_out, output_suffix)
    if (!dir.exists(cond_out)) dir.create(cond_out, recursive = TRUE)
    
    # Save DEGs CSV
    safe_write_csv(degs, file.path(cond_out, sprintf("%s_%s_DEGs_padj0.1_LFC1.csv", cmp_name, condition_name)))
    
    # Map to Entrez IDs
    mapped <- sym_to_entrez(degs$gene)
    entrez_ids <- unique(mapped$ENTREZID)
    
    # ---------------------------------------------------------------------------
    # GO Enrichment (BP/CC/MF)
    # ---------------------------------------------------------------------------
    if (length(entrez_ids) >= 5 && has_clusterProfiler && use_orgdb) {
      for (ont in c("BP", "CC", "MF")) {
        ego <- tryCatch({
          clusterProfiler::enrichGO(gene = entrez_ids, OrgDb = org.Hs.eg.db, keyType = "ENTREZID", ont = ont,
                   pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.2, readable = TRUE)
        }, error = function(e) NULL)

        if (!is.null(ego) && nrow(as.data.frame(ego)) > 0) {
          go_df <- as.data.frame(ego)
          safe_write_csv(go_df, file.path(cond_out, sprintf("%s_%s_GO_%s.csv", cmp_name, condition_name, ont)))
          if (has_enrichplot) {
            save_plot(enrichplot::barplot(ego, showCategory = 20) + ggtitle(sprintf("GO %s Barplot - %s (%s)", ont, cmp_name, condition_name)),
                      file.path(cond_out, sprintf("%s_%s_GO_%s_barplot.pdf", cmp_name, condition_name, ont)))
            save_plot(enrichplot::dotplot(ego, showCategory = 20) + ggtitle(sprintf("GO %s Dotplot - %s (%s)", ont, cmp_name, condition_name)),
                      file.path(cond_out, sprintf("%s_%s_GO_%s_dotplot.pdf", cmp_name, condition_name, ont)))
            save_plot(enrichplot::cnetplot(ego, showCategory = 10, circular = FALSE, colorEdge = TRUE) + ggtitle(sprintf("GO %s Cnet - %s (%s)", ont, cmp_name, condition_name)),
                      file.path(cond_out, sprintf("%s_%s_GO_%s_cnet.pdf", cmp_name, condition_name, ont)), width = 12, height = 10)
          }
        } else {
          message(sprintf("No GO %s enrichment for %s (%s)", ont, cmp_name, condition_name))
        }
      }
    } else if (has_gprofiler) {
      # Fallback via gprofiler2 (symbols, sources: GO)
      for (ont in c("BP", "CC", "MF")) {
        gost_res <- tryCatch({
          gprofiler2::gost(query = degs$gene, organism = "hsapiens", sources = c("GO:BP","GO:CC","GO:MF"),
                 as_short_link = FALSE, significant = TRUE)
        }, error = function(e) NULL)
        if (!is.null(gost_res) && !is.null(gost_res$result)) {
          # Filter to ontology
          go_map <- list(BP = "GO:BP", CC = "GO:CC", MF = "GO:MF")
          df <- gost_res$result %>% dplyr::filter(source == go_map[[ont]])
          # Add explicit genes list and count columns (g:Profiler provides 'intersection')
          if ("intersection" %in% names(df)) {
            df$genes <- gsub("\\s+", "", df$intersection)
            df$gene_count <- ifelse(nzchar(df$genes), lengths(strsplit(df$genes, ",")), 0)
          }
          safe_write_csv(df, file.path(cond_out, sprintf("%s_%s_GO_%s_gprofiler.csv", cmp_name, condition_name, ont)))
          # Prepare top terms
          df_top <- df %>% arrange(p_value) %>% head(20) %>% 
            mutate(term_name = factor(term_name, levels = rev(unique(term_name))))
          
          if (nrow(df_top) > 0) {
            # Bar plot
            p_bar <- ggplot(df_top, aes(x = term_name, y = -log10(p_value))) +
              geom_col(fill = "steelblue") + coord_flip() +
              labs(title = sprintf("GO %s (g:Profiler) - %s (%s)", ont, cmp_name, condition_name), 
                   x = "Term", y = "-log10(p-value)") +
              theme_bw(base_size = 11)
            save_plot(p_bar, file.path(cond_out, sprintf("%s_%s_GO_%s_gprofiler_barplot.pdf", cmp_name, condition_name, ont)))
            
            # Dot plot
            p_dot <- ggplot(df_top, aes(x = -log10(p_value), y = term_name, size = intersection_size)) +
              geom_point(alpha = 0.7, color = "steelblue") +
              labs(title = sprintf("GO %s (g:Profiler) - %s (%s)", ont, cmp_name, condition_name),
                   x = "-log10(p-value)", y = "Term", size = "Gene Count") +
              theme_bw(base_size = 11)
            save_plot(p_dot, file.path(cond_out, sprintf("%s_%s_GO_%s_gprofiler_dotplot.pdf", cmp_name, condition_name, ont)))
            # Write top terms (with genes) to a convenience CSV
            safe_write_csv(df_top, file.path(cond_out, sprintf("%s_%s_GO_%s_gprofiler_top20.csv", cmp_name, condition_name, ont)))
          }
        } else {
          message(sprintf("No GO %s enrichment via gprofiler2 for %s (%s)", ont, cmp_name, condition_name))
        }
      }
    } else {
      message(sprintf("GO enrichment unavailable (missing clusterProfiler/org.Hs.eg.db and gprofiler2) for %s (%s)", cmp_name, condition_name))
    }

    # ---------------------------------------------------------------------------
    # KEGG Enrichment
    # ---------------------------------------------------------------------------
    if (length(entrez_ids) >= 5 && has_clusterProfiler) {
      ekegg <- tryCatch({
        clusterProfiler::enrichKEGG(gene = entrez_ids, organism = "hsa", pvalueCutoff = 0.05)
      }, error = function(e) NULL)

      if (!is.null(ekegg) && nrow(as.data.frame(ekegg)) > 0) {
        kegg_df <- as.data.frame(ekegg)
        safe_write_csv(kegg_df, file.path(cond_out, sprintf("%s_%s_KEGG.csv", cmp_name, condition_name)))
        if (has_enrichplot) {
          save_plot(enrichplot::barplot(ekegg, showCategory = 20) + ggtitle(sprintf("KEGG Barplot - %s (%s)", cmp_name, condition_name)),
                    file.path(cond_out, sprintf("%s_%s_KEGG_barplot.pdf", cmp_name, condition_name)))
          save_plot(enrichplot::dotplot(ekegg, showCategory = 20) + ggtitle(sprintf("KEGG Dotplot - %s (%s)", cmp_name, condition_name)),
                    file.path(cond_out, sprintf("%s_%s_KEGG_dotplot.pdf", cmp_name, condition_name)))
          save_plot(enrichplot::cnetplot(ekegg, showCategory = 10, circular = FALSE, colorEdge = TRUE) + ggtitle(sprintf("KEGG Cnet - %s (%s)", cmp_name, condition_name)),
                    file.path(cond_out, sprintf("%s_%s_KEGG_cnet.pdf", cmp_name, condition_name)), width = 12, height = 10)
        }
      } else {
        message(sprintf("No KEGG enrichment for %s (%s)", cmp_name, condition_name))
      }
    } else {
      message(sprintf("Skipping KEGG via g:Profiler for %s (%s) (per user request)", cmp_name, condition_name))
    }
  }
  
  # Run enrichment analysis for both conditions
  run_enrichment_analysis(degs_cond1, cond1, paste0(cond1, "_up"))
  run_enrichment_analysis(degs_cond2, cond2, paste0(cond2, "_up"))
}

cat("\nEnrichment analysis completed. Results saved under:", OUT_DIR, "\n")


