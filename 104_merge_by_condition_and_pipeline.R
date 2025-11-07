library(dplyr)
library(Seurat)
library(patchwork)
library(here)
library(ggplot2)
library(dittoSeq)

# Load the processed data from step 103 (after high-confidence doublet removal)
seurat_list_high_conf_doublets_removed <- readRDS(file = "103_doublet_calls_qc_and_rm/103_seurat_list_high_conf_doublets_removed_pipeline_rerun_w_cc_regressed.RDS")

# Create output directory - 104_merge_by_condition_and_pipeline if it doesn't exist
if (!dir.exists("104_merge_by_condition_and_pipeline")) dir.create("104_merge_by_condition_and_pipeline")

cat("Starting sample merging by condition and pipeline analysis\n")
cat("Total samples to process:", length(names(seurat_list_high_conf_doublets_removed)), "\n")

# Define conditions and their corresponding samples
conditions <- list(
  condition_2_1 = c("2_2_1", "3_2_1", "4_2_1", "5_2_1"),
  condition_3_1 = c("2_3_1", "3_3_1", "4_3_1", "5_3_1"),
  condition_3_2 = c("2_3_2", "3_3_2", "4_3_2", "5_3_2")
)

# Initialize summary data for merged conditions
merged_summary <- data.frame(
  condition_name = character(),
  samples_included = character(),
  total_cells_before_merge = integer(),
  total_cells_after_merge = integer(),
  total_features = integer(),
  mean_genes_per_cell = numeric(),
  mean_umis_per_cell = numeric(),
  mean_mt_percentage = numeric(),
  stringsAsFactors = FALSE
)

# Process each condition
merged_seurat_list <- list()

for (condition_name in names(conditions)) {
  cat("\nProcessing condition:", condition_name, "\n")
  
  # Get samples for this condition
  condition_samples <- conditions[[condition_name]]
  cat("  Samples to merge:", paste(condition_samples, collapse = ", "), "\n")
  
  # Check which samples are available in the data
  available_samples <- condition_samples[condition_samples %in% names(seurat_list_high_conf_doublets_removed)]
  missing_samples <- condition_samples[!condition_samples %in% names(seurat_list_high_conf_doublets_removed)]
  
  if (length(missing_samples) > 0) {
    cat("  Warning: Missing samples:", paste(missing_samples, collapse = ", "), "\n")
  }
  
  if (length(available_samples) == 0) {
    cat("  Error: No samples available for condition", condition_name, "\n")
    next
  }
  
  cat("  Available samples:", paste(available_samples, collapse = ", "), "\n")
  
  # Get Seurat objects for this condition
  condition_seurat_objects <- seurat_list_high_conf_doublets_removed[available_samples]
  
  # Calculate pre-merge statistics
  total_cells_before <- sum(sapply(condition_seurat_objects, ncol))
  total_features_before <- length(unique(unlist(sapply(condition_seurat_objects, rownames))))
  
  # Add condition metadata to each sample before merging
  for (sample_id in names(condition_seurat_objects)) {
    condition_seurat_objects[[sample_id]]$sample_id <- sample_id
    condition_seurat_objects[[sample_id]]$condition <- condition_name
  }
  
  # Merge samples for this condition
  cat("  Merging", length(condition_seurat_objects), "samples...\n")
  merged_seurat <- merge(condition_seurat_objects[[1]], 
                        y = condition_seurat_objects[-1], 
                        add.cell.ids = names(condition_seurat_objects),
                        project = condition_name)
  
  # Calculate post-merge statistics
  total_cells_after <- ncol(merged_seurat)
  total_features_after <- nrow(merged_seurat)
  mean_genes_per_cell <- round(mean(merged_seurat$nFeature_RNA), 2)
  mean_umis_per_cell <- round(mean(merged_seurat$nCount_RNA), 2)
  mean_mt_percentage <- round(mean(merged_seurat$percent.mt), 2)
  
  # Store merged object
  merged_seurat_list[[condition_name]] <- merged_seurat
  
  # Add to summary
  merged_summary <- rbind(merged_summary, data.frame(
    condition_name = condition_name,
    samples_included = paste(available_samples, collapse = ";"),
    total_cells_before_merge = total_cells_before,
    total_cells_after_merge = total_cells_after,
    total_features = total_features_after,
    mean_genes_per_cell = mean_genes_per_cell,
    mean_umis_per_cell = mean_umis_per_cell,
    mean_mt_percentage = mean_mt_percentage,
    stringsAsFactors = FALSE
  ))
  
  cat("    Cells before merge:", total_cells_before, "\n")
  cat("    Cells after merge:", total_cells_after, "\n")
  cat("    Total features:", total_features_after, "\n")
  cat("    Mean genes per cell:", mean_genes_per_cell, "\n")
  cat("    Mean UMIs per cell:", mean_umis_per_cell, "\n")
  cat("    Mean MT percentage:", mean_mt_percentage, "\n")
}

# Save merged summary
write.csv(merged_summary, file = "104_merge_by_condition_and_pipeline/104_merged_conditions_summary.csv", row.names = FALSE)

# Run standard Seurat pipeline for each merged condition
cat("\nRunning standard Seurat pipeline for each merged condition\n")

for (condition_name in names(merged_seurat_list)) {
  cat("\nProcessing pipeline for condition:", condition_name, "\n")
  
  seurat_obj <- merged_seurat_list[[condition_name]]
  
  # Step 1: Normalization and feature selection
  cat("  Step 1: Normalization and feature selection\n")
  seurat_obj <- NormalizeData(seurat_obj, normalization.method = "LogNormalize", scale.factor = 10000)
  seurat_obj <- FindVariableFeatures(seurat_obj, selection.method = "vst", nfeatures = 2000)
  
  # Step 2: Scale data and regress out cell cycle
  cat("  Step 2: Scaling and cell cycle regression\n")
  seurat_obj <- ScaleData(seurat_obj, vars.to.regress = c("S.Score", "G2M.Score"), features = rownames(seurat_obj))
  
  # Step 3: PCA
  cat("  Step 3: Principal component analysis\n")
  seurat_obj <- RunPCA(seurat_obj, features = VariableFeatures(object = seurat_obj))
  
  # Step 4: Clustering
  cat("  Step 4: Clustering\n")
  seurat_obj <- FindNeighbors(seurat_obj, dims = 1:30)
  seurat_obj <- FindClusters(seurat_obj, resolution = 0.5)
  
  # Step 5: UMAP
  cat("  Step 5: UMAP embedding\n")
  seurat_obj <- RunUMAP(seurat_obj, dims = 1:30)
  
  # Update the merged object
  merged_seurat_list[[condition_name]] <- seurat_obj
  
  cat("    Clusters identified:", length(levels(seurat_obj$seurat_clusters)), "\n")
  cat("    Cells in final object:", ncol(seurat_obj), "\n")
}

# Create QC plots for each merged condition
cat("\nCreating QC plots for merged conditions\n")

for (condition_name in names(merged_seurat_list)) {
  cat("  Creating QC plots for", condition_name, "\n")
  
  seurat_obj <- merged_seurat_list[[condition_name]]
  
  # UMAP plots
  pdf(file = paste0("104_merge_by_condition_and_pipeline/104_umap_plots_", condition_name, ".pdf"), width = 15, height = 5)
  
  # UMAP by clusters
  p1 <- DimPlot(seurat_obj, reduction = "umap", group.by = "seurat_clusters", label = TRUE, repel = TRUE) +
    ggtitle(paste("UMAP - Clusters -", condition_name))
  
  # UMAP by sample
  p2 <- DimPlot(seurat_obj, reduction = "umap", group.by = "sample_id", label = TRUE, repel = TRUE) +
    ggtitle(paste("UMAP - Samples -", condition_name))
  
  # UMAP by condition
  p3 <- DimPlot(seurat_obj, reduction = "umap", group.by = "condition") +
    ggtitle(paste("UMAP - Condition -", condition_name))
  
  combined_plot <- p1 | p2 | p3
  print(combined_plot)
  dev.off()
  
  # Violin plots for QC metrics
  pdf(file = paste0("104_merge_by_condition_and_pipeline/104_violin_plots_qc_", condition_name, ".pdf"), width = 12, height = 8)
  
  p <- VlnPlot(seurat_obj, 
               features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), 
               ncol = 3,
               pt.size = 0.1) +
    plot_annotation(title = paste("QC Metrics -", condition_name))
  
  print(p)
  dev.off()
  
  # Feature plots for top variable features
  pdf(file = paste0("104_merge_by_condition_and_pipeline/104_feature_plots_top_genes_", condition_name, ".pdf"), width = 15, height = 10)
  
  top_features <- head(VariableFeatures(seurat_obj), 6)
  p <- FeaturePlot(seurat_obj, features = top_features, ncol = 3) +
    plot_annotation(title = paste("Top Variable Features -", condition_name))
  
  print(p)
  dev.off()
  
  # Elbow plot for PCA
  pdf(file = paste0("104_merge_by_condition_and_pipeline/104_elbow_plot_", condition_name, ".pdf"), width = 8, height = 6)
  
  p <- ElbowPlot(seurat_obj, ndims = 50) +
    ggtitle(paste("PCA Elbow Plot -", condition_name))
  
  print(p)
  dev.off()
}

# Find markers for each condition
cat("\nFinding markers for each condition\n")

for (condition_name in names(merged_seurat_list)) {
  cat("  Finding markers for", condition_name, "\n")
  
  seurat_obj <- merged_seurat_list[[condition_name]]
  
  # Find markers
  markers <- FindAllMarkers(seurat_obj, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
  
  # Save markers
  write.csv(markers, file = paste0("104_merge_by_condition_and_pipeline/104_markers_", condition_name, ".csv"), row.names = FALSE)
  
  # Get top 5 markers per cluster
  top_markers <- markers %>%
    group_by(cluster) %>%
    slice_max(n = 5, order_by = avg_log2FC)
  
  # Save top markers
  write.csv(top_markers, file = paste0("104_merge_by_condition_and_pipeline/104_top5_markers_", condition_name, ".csv"), row.names = FALSE)
  
  # Create heatmap of top markers
  if (nrow(top_markers) > 0) {
    pdf(file = paste0("104_merge_by_condition_and_pipeline/104_heatmap_top_markers_", condition_name, ".pdf"), width = 12, height = 10)
    
    top_marker_genes <- unique(top_markers$gene)
    p <- DoHeatmap(seurat_obj, features = top_marker_genes, size = 3) +
      ggtitle(paste("Top Markers Heatmap -", condition_name))
    
    print(p)
    dev.off()
  }
  
  cat("    Total markers found:", nrow(markers), "\n")
  cat("    Top markers per cluster saved\n")
}

# Save final merged Seurat objects
cat("\nSaving final merged Seurat objects\n")

for (condition_name in names(merged_seurat_list)) {
  cat("  Saving", condition_name, "\n")
  saveRDS(merged_seurat_list[[condition_name]], 
          file = paste0("104_merge_by_condition_and_pipeline/104_seurat_merged_", condition_name, "_pipeline_complete.RDS"))
}

# Print final summary
cat("\nMerged Conditions and Pipeline Analysis Summary:\n")
cat("==============================================\n")
print(merged_summary)

cat("\nMerged conditions and pipeline analysis complete!\n")
cat("Results saved in: 104_merge_by_condition_and_pipeline/\n")
cat("Final merged objects saved as: 104_seurat_merged_[condition]_pipeline_complete.RDS\n")

cat("\nConditions processed:\n")
for (condition_name in names(merged_seurat_list)) {
  cat("  -", condition_name, ":", ncol(merged_seurat_list[[condition_name]]), "cells\n")
}
