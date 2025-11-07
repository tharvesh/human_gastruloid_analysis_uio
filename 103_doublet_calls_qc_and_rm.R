library(dplyr)
library(Seurat)
library(patchwork)
library(here)
library(ggplot2)
library(dittoSeq)
library(scDblFinder)
library(SingleCellExperiment)

# Load the processed data from step 102 (after low quality cluster removal)
seurat_list_feature_count_filtered_mt_filtered <- readRDS(file = "102_rm_low_quality_cluster_each_sample/102_rm_low_quality_cluster_each_sample_seu_obj_low_qual_cells_removed_pipeline_rerun_w_cc_regressed.RDS")

# Create output directory - 103_doublet_calls_qc_and_rm if it doesn't exist
if (!dir.exists("103_doublet_calls_qc_and_rm")) dir.create("103_doublet_calls_qc_and_rm")

cat("Starting doublet detection and QC for", length(names(seurat_list_feature_count_filtered_mt_filtered)), "samples\n")

# Initialize summary data for doublet detection results
doublet_summary <- data.frame(
  sample_name = character(),
  total_cells = integer(),
  singlets = integer(),
  doublets = integer(),
  doublet_percentage = numeric(),
  mean_doublet_score = numeric(),
  median_doublet_score = numeric(),
  stringsAsFactors = FALSE
)

# Run doublet detection for each sample
for (sample_id in names(seurat_list_feature_count_filtered_mt_filtered)) {
  cat("Processing doublet detection for sample:", sample_id, "\n")
  
  # Run doublet detection using scDblFinder
  tryCatch({
    # Convert Seurat object to SingleCellExperiment
    sce <- as.SingleCellExperiment(seurat_list_feature_count_filtered_mt_filtered[[sample_id]])
    
    # Run scDblFinder
    sce <- scDblFinder(sce)
    
    # Convert back to Seurat and add doublet information
    seurat_obj <- as.Seurat(sce)
    seurat_list_feature_count_filtered_mt_filtered[[sample_id]] <- seurat_obj
    
    # Check if doublet information was added
    if (!"scDblFinder.class" %in% colnames(seurat_list_feature_count_filtered_mt_filtered[[sample_id]]@meta.data)) {
      cat("  Warning: scDblFinder results not found in metadata for", sample_id, "\n")
      next
    }
    
    # Get doublet statistics
    doublet_stats <- table(seurat_list_feature_count_filtered_mt_filtered[[sample_id]]$scDblFinder.class)
    total_cells <- ncol(seurat_list_feature_count_filtered_mt_filtered[[sample_id]])
    doublet_percentage <- round((doublet_stats["doublet"] / total_cells) * 100, 2)
    mean_score <- round(mean(seurat_list_feature_count_filtered_mt_filtered[[sample_id]]$scDblFinder.score, na.rm = TRUE), 3)
    median_score <- round(median(seurat_list_feature_count_filtered_mt_filtered[[sample_id]]$scDblFinder.score, na.rm = TRUE), 3)
    
    cat("  Doublet detection results:\n")
    cat("    Total cells:", total_cells, "\n")
    cat("    Singlets:", doublet_stats["singlet"], "\n")
    cat("    Doublets:", doublet_stats["doublet"], "\n")
    cat("    Doublet percentage:", doublet_percentage, "%\n")
    cat("    Mean doublet score:", mean_score, "\n")
    cat("    Median doublet score:", median_score, "\n")
    
    # Add to summary data
    doublet_summary <- rbind(doublet_summary, data.frame(
      sample_name = sample_id,
      total_cells = total_cells,
      singlets = doublet_stats["singlet"],
      doublets = doublet_stats["doublet"],
      doublet_percentage = doublet_percentage,
      mean_doublet_score = mean_score,
      median_doublet_score = median_score,
      stringsAsFactors = FALSE
    ))
    
  }, error = function(e) {
    cat("  Error processing", sample_id, ":", e$message, "\n")
  })
}

# Save doublet detection summary
write.csv(doublet_summary, file = "103_doublet_calls_qc_and_rm/103_doublet_detection_summary.csv", row.names = FALSE)

# Create QC plots for doublet detection results
cat("Creating QC plots for doublet detection results\n")

# Plot doublet percentage across samples
pdf(file = "103_doublet_calls_qc_and_rm/103_doublet_percentage_across_samples.pdf", width = 12, height = 8)
p1 <- ggplot(doublet_summary, aes(x = reorder(sample_name, doublet_percentage), y = doublet_percentage)) +
  geom_bar(stat = "identity", fill = "steelblue", alpha = 0.7) +
  geom_hline(yintercept = 5, color = "red", linetype = "dashed", size = 1) +
  geom_hline(yintercept = 10, color = "orange", linetype = "dashed", size = 1) +
  labs(title = "Doublet Percentage Across Samples",
       x = "Sample ID",
       y = "Doublet Percentage (%)") +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
    axis.title = element_text(size = 14, face = "bold"),
    axis.text = element_text(size = 12),
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank()
  ) +
  annotate("text", x = 1, y = 12, label = "10% threshold", color = "orange", hjust = 0) +
  annotate("text", x = 1, y = 7, label = "5% threshold", color = "red", hjust = 0)
print(p1)
dev.off()

# Plot doublet score distribution
pdf(file = "103_doublet_calls_qc_and_rm/103_doublet_score_distribution.pdf", width = 12, height = 8)
p2 <- ggplot(doublet_summary, aes(x = reorder(sample_name, mean_doublet_score), y = mean_doublet_score)) +
  geom_bar(stat = "identity", fill = "darkgreen", alpha = 0.7) +
  labs(title = "Mean Doublet Score Across Samples",
       x = "Sample ID",
       y = "Mean Doublet Score") +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
    axis.title = element_text(size = 14, face = "bold"),
    axis.text = element_text(size = 12),
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank()
  )
print(p2)
dev.off()

# Regenerate UMAP for samples with doublet information
cat("Regenerating UMAP for doublet visualization\n")

for (sample_id in names(seurat_list_feature_count_filtered_mt_filtered)) {
  if ("scDblFinder.class" %in% colnames(seurat_list_feature_count_filtered_mt_filtered[[sample_id]]@meta.data)) {
    cat("  Regenerating UMAP for", sample_id, "\n")
    
    # Quick processing for UMAP
    seurat_obj <- seurat_list_feature_count_filtered_mt_filtered[[sample_id]]
    seurat_obj <- NormalizeData(seurat_obj, normalization.method = "LogNormalize", scale.factor = 10000)
    seurat_obj <- FindVariableFeatures(seurat_obj, selection.method = "vst", nfeatures = 2000)
    seurat_obj <- ScaleData(seurat_obj)
    seurat_obj <- RunPCA(seurat_obj, features = VariableFeatures(object = seurat_obj))
    seurat_obj <- RunUMAP(seurat_obj, dims = 1:15)
    
    seurat_list_feature_count_filtered_mt_filtered[[sample_id]] <- seurat_obj
  }
}

# Create UMAP plots for each sample showing doublet classification
cat("Creating UMAP plots showing doublet classification\n")

for (sample_id in names(seurat_list_feature_count_filtered_mt_filtered)) {
  if ("scDblFinder.class" %in% colnames(seurat_list_feature_count_filtered_mt_filtered[[sample_id]]@meta.data)) {
    cat("  Creating UMAP plots for", sample_id, "\n")
    
    # UMAP plot colored by doublet classification
    pdf(file = paste0("103_doublet_calls_qc_and_rm/103_umap_doublet_classification_", sample_id, ".pdf"), width = 12, height = 6)
    
    p1 <- DimPlot(seurat_list_feature_count_filtered_mt_filtered[[sample_id]], 
                  reduction = "umap", 
                  group.by = "scDblFinder.class", 
                  label = TRUE, 
                  repel = TRUE) +
      ggtitle(paste("Doublet Classification -", sample_id)) +
      theme_minimal() +
      theme(
        plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
        axis.title = element_text(size = 14, face = "bold"),
        axis.text = element_text(size = 12),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank()
      )
    
    # UMAP plot colored by doublet score
    p2 <- FeaturePlot(seurat_list_feature_count_filtered_mt_filtered[[sample_id]], 
                      features = "scDblFinder.score", 
                      reduction = "umap") +
      ggtitle(paste("Doublet Score -", sample_id)) +
      theme_minimal() +
      theme(
        plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
        axis.title = element_text(size = 14, face = "bold"),
        axis.text = element_text(size = 12),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank()
      )
    
    # Combine plots
    combined_plot <- p1 + p2
    print(combined_plot)
    dev.off()
  }
}

# Create violin plots showing doublet scores by cluster
cat("Creating violin plots showing doublet scores by cluster\n")

for (sample_id in names(seurat_list_feature_count_filtered_mt_filtered)) {
  if ("scDblFinder.score" %in% colnames(seurat_list_feature_count_filtered_mt_filtered[[sample_id]]@meta.data)) {
    cat("  Creating violin plots for", sample_id, "\n")
    
    pdf(file = paste0("103_doublet_calls_qc_and_rm/103_violin_doublet_scores_by_cluster_", sample_id, ".pdf"), width = 10, height = 6)
    p <- VlnPlot(seurat_list_feature_count_filtered_mt_filtered[[sample_id]], 
                 features = "scDblFinder.score", 
                 group.by = "seurat_clusters") +
      ggtitle(paste("Doublet Scores by Cluster -", sample_id)) +
      theme_minimal() +
      theme(
        plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
        axis.title = element_text(size = 14, face = "bold"),
        axis.text = element_text(size = 12),
        axis.text.x = element_text(angle = 45, hjust = 1),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank()
      )
    print(p)
    dev.off()
  }
}

# Create feature scatter plots showing relationship between doublet scores and QC metrics
cat("Creating feature scatter plots for doublet QC\n")

for (sample_id in names(seurat_list_feature_count_filtered_mt_filtered)) {
  if ("scDblFinder.score" %in% colnames(seurat_list_feature_count_filtered_mt_filtered[[sample_id]]@meta.data)) {
    cat("  Creating feature scatter plots for", sample_id, "\n")
    
    pdf(file = paste0("103_doublet_calls_qc_and_rm/103_feature_scatter_doublet_qc_", sample_id, ".pdf"), width = 12, height = 4)
    
    # Doublet score vs nCount_RNA
    p1 <- FeatureScatter(seurat_list_feature_count_filtered_mt_filtered[[sample_id]], 
                         feature1 = "nCount_RNA", 
                         feature2 = "scDblFinder.score",
                         group.by = "scDblFinder.class") +
      ggtitle(paste("Doublet Score vs nCount_RNA -", sample_id)) +
      theme_minimal() +
      theme(
        plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
        axis.title = element_text(size = 12, face = "bold"),
        axis.text = element_text(size = 10)
      )
    
    # Doublet score vs nFeature_RNA
    p2 <- FeatureScatter(seurat_list_feature_count_filtered_mt_filtered[[sample_id]], 
                         feature1 = "nFeature_RNA", 
                         feature2 = "scDblFinder.score",
                         group.by = "scDblFinder.class") +
      ggtitle(paste("Doublet Score vs nFeature_RNA -", sample_id)) +
      theme_minimal() +
      theme(
        plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
        axis.title = element_text(size = 12, face = "bold"),
        axis.text = element_text(size = 10)
      )
    
    combined_plot <- p1 + p2
    print(combined_plot)
    dev.off()
  }
}

# Remove doublets with score above 0.7 from each sample
cat("Removing doublets with score > 0.7 from each sample\n")

for (sample_id in names(seurat_list_feature_count_filtered_mt_filtered)) {
  if ("scDblFinder.score" %in% colnames(seurat_list_feature_count_filtered_mt_filtered[[sample_id]]@meta.data)) {
    cat("  Removing high-confidence doublets from", sample_id, "\n")
    
    # Count cells before removal
    cells_before <- ncol(seurat_list_feature_count_filtered_mt_filtered[[sample_id]])
    
    # Get doublet score threshold information
    doublet_scores <- seurat_list_feature_count_filtered_mt_filtered[[sample_id]]$scDblFinder.score
    high_conf_doublets <- sum(doublet_scores > 0.7, na.rm = TRUE)
    total_doublets <- sum(seurat_list_feature_count_filtered_mt_filtered[[sample_id]]$scDblFinder.class == "doublet", na.rm = TRUE)
    
    cat("    Total doublets identified:", total_doublets, "\n")
    cat("    High-confidence doublets (score > 0.7):", high_conf_doublets, "\n")
    cat("    Low-confidence doublets kept:", total_doublets - high_conf_doublets, "\n")
    
    # Remove only high-confidence doublets (score > 0.7)
    seurat_list_feature_count_filtered_mt_filtered[[sample_id]] <- subset(
      seurat_list_feature_count_filtered_mt_filtered[[sample_id]], 
      scDblFinder.score <= 0.7
    )
    
    # Count cells after removal
    cells_after <- ncol(seurat_list_feature_count_filtered_mt_filtered[[sample_id]])
    cells_removed <- cells_before - cells_after
    
    cat("    Cells before:", cells_before, "\n")
    cat("    Cells after:", cells_after, "\n")
    cat("    High-confidence doublets removed:", cells_removed, "\n")
  }
}

# Re-run the analysis pipeline after doublet removal
cat("Re-running analysis pipeline after doublet removal\n")

for (sample_id in names(seurat_list_feature_count_filtered_mt_filtered)) {
  cat("  Re-processing", sample_id, "\n")
  
  # Normalize data
  seurat_list_feature_count_filtered_mt_filtered[[sample_id]] <- NormalizeData(
    seurat_list_feature_count_filtered_mt_filtered[[sample_id]], 
    normalization.method = "LogNormalize", 
    scale.factor = 10000
  )
  
  # Find variable features
  seurat_list_feature_count_filtered_mt_filtered[[sample_id]] <- FindVariableFeatures(
    seurat_list_feature_count_filtered_mt_filtered[[sample_id]], 
    selection.method = "vst", 
    nfeatures = 2000
  )
  
  # Scale data
  seurat_list_feature_count_filtered_mt_filtered[[sample_id]] <- ScaleData(
    seurat_list_feature_count_filtered_mt_filtered[[sample_id]]
  )
  
  # Cell cycle scoring and regression
  seurat_list_feature_count_filtered_mt_filtered[[sample_id]] <- CellCycleScoring(
    seurat_list_feature_count_filtered_mt_filtered[[sample_id]], 
    s.features = cc.genes$s.genes, 
    g2m.features = cc.genes$g2m.genes
  )
  seurat_list_feature_count_filtered_mt_filtered[[sample_id]] <- ScaleData(
    seurat_list_feature_count_filtered_mt_filtered[[sample_id]], 
    vars.to.regress = c("S.Score", "G2M.Score")
  )
  
  # Run PCA
  seurat_list_feature_count_filtered_mt_filtered[[sample_id]] <- RunPCA(
    seurat_list_feature_count_filtered_mt_filtered[[sample_id]], 
    features = VariableFeatures(object = seurat_list_feature_count_filtered_mt_filtered[[sample_id]])
  )
  
  # Find neighbors and clusters
  seurat_list_feature_count_filtered_mt_filtered[[sample_id]] <- FindNeighbors(
    seurat_list_feature_count_filtered_mt_filtered[[sample_id]], 
    dims = 1:15
  )
  seurat_list_feature_count_filtered_mt_filtered[[sample_id]] <- FindClusters(
    seurat_list_feature_count_filtered_mt_filtered[[sample_id]], 
    resolution = 0.5
  )
  
  # Run UMAP
  seurat_list_feature_count_filtered_mt_filtered[[sample_id]] <- RunUMAP(
    seurat_list_feature_count_filtered_mt_filtered[[sample_id]], 
    dims = 1:15
  )
}

# Create final UMAP plots after doublet removal
cat("Creating final UMAP plots after doublet removal\n")

for (sample_id in names(seurat_list_feature_count_filtered_mt_filtered)) {
  cat("  Creating final UMAP plot for", sample_id, "\n")
  
  pdf(file = paste0("103_doublet_calls_qc_and_rm/103_final_umap_after_doublet_removal_", sample_id, ".pdf"), width = 8, height = 8)
  p <- DimPlot(seurat_list_feature_count_filtered_mt_filtered[[sample_id]], reduction = "umap") +
    ggtitle(paste("Final UMAP after Doublet Removal -", sample_id)) +
    theme_minimal() +
    theme(
      plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
      axis.title = element_text(size = 14, face = "bold"),
      axis.text = element_text(size = 12),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank()
    )
  print(p)
  dev.off()
}

# Create final violin plots after doublet removal
cat("Creating final QC violin plots after doublet removal\n")

for (sample_id in names(seurat_list_feature_count_filtered_mt_filtered)) {
  cat("  Creating final violin plots for", sample_id, "\n")
  
  pdf(file = paste0("103_doublet_calls_qc_and_rm/103_final_qc_violin_after_doublet_removal_", sample_id, ".pdf"), width = 12, height = 6)
  p <- VlnPlot(seurat_list_feature_count_filtered_mt_filtered[[sample_id]], 
               features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), 
               ncol = 3,
               pt.size = 0.1) +
    ggtitle(paste("Final QC Metrics after Doublet Removal -", sample_id)) +
    theme_minimal() +
    theme(
      plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
      axis.title = element_text(size = 14, face = "bold"),
      axis.text = element_text(size = 12),
      axis.text.x = element_text(angle = 45, hjust = 1),
      strip.text = element_text(size = 14, face = "bold"),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank()
    )
  print(p)
  dev.off()
}

# Save the final processed Seurat objects
cat("Saving final processed Seurat objects\n")
saveRDS(seurat_list_feature_count_filtered_mt_filtered, 
        file = "103_doublet_calls_qc_and_rm/103_seurat_list_high_conf_doublets_removed_pipeline_rerun_w_cc_regressed.RDS")

# Create final summary
final_summary <- data.frame(
  sample_name = character(),
  cells_before_high_conf_doublet_removal = integer(),
  cells_after_high_conf_doublet_removal = integer(),
  high_conf_doublets_removed = integer(),
  total_doublets_identified = integer(),
  low_conf_doublets_kept = integer(),
  doublet_percentage_identified = numeric(),
  high_conf_doublet_percentage_removed = numeric(),
  stringsAsFactors = FALSE
)

for (sample_id in names(seurat_list_feature_count_filtered_mt_filtered)) {
  if (sample_id %in% doublet_summary$sample_name) {
    cells_after <- ncol(seurat_list_feature_count_filtered_mt_filtered[[sample_id]])
    cells_before <- doublet_summary[doublet_summary$sample_name == sample_id, "total_cells"]
    high_conf_doublets_removed <- cells_before - cells_after
    total_doublets <- doublet_summary[doublet_summary$sample_name == sample_id, "doublets"]
    low_conf_doublets_kept <- total_doublets - high_conf_doublets_removed
    doublet_pct_identified <- doublet_summary[doublet_summary$sample_name == sample_id, "doublet_percentage"]
    high_conf_doublet_pct_removed <- round((high_conf_doublets_removed / cells_before) * 100, 2)
    
    final_summary <- rbind(final_summary, data.frame(
      sample_name = sample_id,
      cells_before_high_conf_doublet_removal = cells_before,
      cells_after_high_conf_doublet_removal = cells_after,
      high_conf_doublets_removed = high_conf_doublets_removed,
      total_doublets_identified = total_doublets,
      low_conf_doublets_kept = low_conf_doublets_kept,
      doublet_percentage_identified = doublet_pct_identified,
      high_conf_doublet_percentage_removed = high_conf_doublet_pct_removed,
      stringsAsFactors = FALSE
    ))
  }
}

write.csv(final_summary, file = "103_doublet_calls_qc_and_rm/103_final_summary_after_high_conf_doublet_removal.csv", row.names = FALSE)

# Print summary
cat("\nDoublet Detection and Removal Summary:\n")
cat("=====================================\n")
cat("Doublet Detection Results:\n")
print(doublet_summary)
cat("\nFinal Summary After High-Confidence Doublet Removal (score > 0.7):\n")
print(final_summary)

cat("\nDoublet detection and high-confidence doublet removal analysis complete!\n")
cat("Threshold used: scDblFinder score > 0.7\n")
cat("Results saved in: 103_doublet_calls_qc_and_rm/\n")
cat("Final processed objects saved as: 103_seurat_list_high_conf_doublets_removed_pipeline_rerun_w_cc_regressed.RDS\n")
