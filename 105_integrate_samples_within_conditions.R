library(dplyr)
library(Seurat)
library(patchwork)
library(here)
library(ggplot2)
library(dittoSeq)

# Load the processed data from step 103 (after high-confidence doublet removal)
seurat_list_high_conf_doublets_removed <- readRDS(file = "103_doublet_calls_qc_and_rm/103_seurat_list_high_conf_doublets_removed_pipeline_rerun_w_cc_regressed.RDS")

# Create output directory - 105_integrate_samples_within_conditions if it doesn't exist
if (!dir.exists("105_integrate_samples_within_conditions")) dir.create("105_integrate_samples_within_conditions")

cat("Starting sample integration within conditions\n")
cat("Total samples to process:", length(names(seurat_list_high_conf_doublets_removed)), "\n")

# Define conditions and their corresponding samples
conditions <- list(
  condition_2_1 = c("2_2_1", "3_2_1", "4_2_1", "5_2_1"),
  condition_3_1 = c("2_3_1", "3_3_1", "4_3_1", "5_3_1"),
  condition_3_2 = c("2_3_2", "3_3_2", "4_3_2", "5_3_2")
)

# Initialize summary data for integration
integration_summary <- data.frame(
  condition_name = character(),
  samples_integrated = character(),
  total_cells_before_integration = integer(),
  total_cells_after_integration = integer(),
  integration_features = integer(),
  integration_anchors = integer(),
  stringsAsFactors = FALSE
)

# Process each condition
integrated_seurat_list <- list()

for (condition_name in names(conditions)) {
  cat("\nProcessing condition:", condition_name, "\n")
  
  # Get samples for this condition
  condition_samples <- conditions[[condition_name]]
  cat("  Samples to integrate:", paste(condition_samples, collapse = ", "), "\n")
  
  # Check which samples are available in the data
  available_samples <- condition_samples[condition_samples %in% names(seurat_list_high_conf_doublets_removed)]
  missing_samples <- condition_samples[!condition_samples %in% names(seurat_list_high_conf_doublets_removed)]
  
  if (length(missing_samples) > 0) {
    cat("  Warning: Missing samples:", paste(missing_samples, collapse = ", "), "\n")
  }
  
  if (length(available_samples) < 2) {
    cat("  Warning: Need at least 2 samples for integration. Skipping condition", condition_name, "\n")
    next
  }
  
  cat("  Available samples:", paste(available_samples, collapse = ", "), "\n")
  
  # Get Seurat objects for this condition
  condition_seurat_objects <- seurat_list_high_conf_doublets_removed[available_samples]
  
  # Calculate pre-integration statistics
  total_cells_before <- sum(sapply(condition_seurat_objects, ncol))
  
  # Add condition and sample metadata
  for (sample_id in names(condition_seurat_objects)) {
    condition_seurat_objects[[sample_id]]$sample_id <- sample_id
    condition_seurat_objects[[sample_id]]$condition <- condition_name
  }
  
  # Step 1: Normalize and find variable features for each sample
  cat("  Step 1: Normalizing and finding variable features\n")
  condition_seurat_objects <- lapply(condition_seurat_objects, function(x) {
    x <- NormalizeData(x)
    x <- FindVariableFeatures(x, selection.method = "vst", nfeatures = 2000)
    return(x)
  })
  
  # Step 2: Select integration features
  cat("  Step 2: Selecting integration features\n")
  integration_features <- SelectIntegrationFeatures(object.list = condition_seurat_objects, nfeatures = 5000)
  cat("    Number of integration features:", length(integration_features), "\n")
  
  # Step 3: Prepare integration (scale data and run PCA)
  cat("  Step 3: Preparing for integration (scaling and PCA)\n")
  condition_seurat_objects <- lapply(condition_seurat_objects, function(x) {
    x <- ScaleData(x, features = integration_features, verbose = FALSE)
    x <- RunPCA(x, features = integration_features, verbose = FALSE)
    return(x)
  })
  
  # Step 4: Find integration anchors
  cat("  Step 4: Finding integration anchors\n")
  integration_anchors <- FindIntegrationAnchors(
    object.list = condition_seurat_objects,
    anchor.features = integration_features,
    reduction = "rpca",
    dims = 1:50
  )
  
  cat("    Number of integration anchors:", length(integration_anchors@anchors$anchor1), "\n")
  
  # Step 5: Integrate data
  cat("  Step 5: Integrating data\n")
  integrated_seurat <- IntegrateData(anchorset = integration_anchors, dims = 1:50)
  
  # Calculate post-integration statistics
  total_cells_after <- ncol(integrated_seurat)
  
  # Step 6: Run standard pipeline on integrated data
  cat("  Step 6: Running standard pipeline on integrated data\n")
  
  # Switch to integrated assay and scale
  DefaultAssay(integrated_seurat) <- "integrated"
  
  # Scale data and regress out cell cycle
  integrated_seurat <- ScaleData(integrated_seurat, vars.to.regress = c("S.Score", "G2M.Score"), verbose = FALSE)
  
  # Run PCA
  integrated_seurat <- RunPCA(integrated_seurat, npcs = 50, verbose = FALSE)
  
  # Find neighbors and clusters
  integrated_seurat <- FindNeighbors(integrated_seurat, reduction = "pca", dims = 1:50)
  integrated_seurat <- FindClusters(integrated_seurat, resolution = 0.5)
  
  # Run UMAP
  integrated_seurat <- RunUMAP(integrated_seurat, reduction = "pca", dims = 1:50)
  
  # Store integrated object
  integrated_seurat_list[[condition_name]] <- integrated_seurat
  
  # Add to summary
  integration_summary <- rbind(integration_summary, data.frame(
    condition_name = condition_name,
    samples_integrated = paste(available_samples, collapse = ";"),
    total_cells_before_integration = total_cells_before,
    total_cells_after_integration = total_cells_after,
    integration_features = length(integration_features),
    integration_anchors = length(integration_anchors@anchors$anchor1),
    stringsAsFactors = FALSE
  ))
  
  cat("    Cells before integration:", total_cells_before, "\n")
  cat("    Cells after integration:", total_cells_after, "\n")
  cat("    Clusters identified:", length(levels(integrated_seurat$seurat_clusters)), "\n")
}

# Save integration summary
write.csv(integration_summary, file = "105_integrate_samples_within_conditions/105_integration_summary.csv", row.names = FALSE)

# Create QC plots for each integrated condition
cat("\nCreating QC plots for integrated conditions\n")

for (condition_name in names(integrated_seurat_list)) {
  cat("  Creating QC plots for", condition_name, "\n")
  
  seurat_obj <- integrated_seurat_list[[condition_name]]
  
  # UMAP plots
  pdf(file = paste0("105_integrate_samples_within_conditions/105_integrated_umap_plots_", condition_name, ".pdf"), width = 20, height = 5)
  
  # UMAP by clusters
  p1 <- DimPlot(seurat_obj, reduction = "umap", group.by = "seurat_clusters", label = TRUE, repel = TRUE) +
    ggtitle(paste("UMAP - Clusters -", condition_name))
  
  # UMAP by sample (before integration)
  p2 <- DimPlot(seurat_obj, reduction = "umap", group.by = "sample_id", label = TRUE, repel = TRUE) +
    ggtitle(paste("UMAP - Samples -", condition_name))
  
  # UMAP by condition
  p3 <- DimPlot(seurat_obj, reduction = "umap", group.by = "condition") +
    ggtitle(paste("UMAP - Condition -", condition_name))
  
  # UMAP colored by nFeature_RNA to check integration quality
  p4 <- FeaturePlot(seurat_obj, features = "nFeature_RNA", reduction = "umap") +
    ggtitle(paste("UMAP - nFeature_RNA -", condition_name))
  
  combined_plot <- p1 | p2 | p3 | p4
  print(combined_plot)
  dev.off()
  
  # Violin plots for QC metrics
  pdf(file = paste0("105_integrate_samples_within_conditions/105_integrated_violin_plots_qc_", condition_name, ".pdf"), width = 15, height = 5)
  
  p <- VlnPlot(seurat_obj, 
               features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), 
               group.by = "sample_id",
               ncol = 3,
               pt.size = 0.1) +
    plot_annotation(title = paste("QC Metrics by Sample -", condition_name))
  
  print(p)
  dev.off()
  
  # PCA plots
  pdf(file = paste0("105_integrate_samples_within_conditions/105_integrated_pca_plots_", condition_name, ".pdf"), width = 15, height = 5)
  
  # PCA by clusters
  p1 <- DimPlot(seurat_obj, reduction = "pca", group.by = "seurat_clusters", label = TRUE, repel = TRUE) +
    ggtitle(paste("PCA - Clusters -", condition_name))
  
  # PCA by sample
  p2 <- DimPlot(seurat_obj, reduction = "pca", group.by = "sample_id", label = TRUE, repel = TRUE) +
    ggtitle(paste("PCA - Samples -", condition_name))
  
  # PCA by condition
  p3 <- DimPlot(seurat_obj, reduction = "pca", group.by = "condition") +
    ggtitle(paste("PCA - Condition -", condition_name))
  
  combined_pca <- p1 | p2 | p3
  print(combined_pca)
  dev.off()
  
  # Elbow plot for PCA
  pdf(file = paste0("105_integrate_samples_within_conditions/105_integrated_elbow_plot_", condition_name, ".pdf"), width = 8, height = 6)
  
  p <- ElbowPlot(seurat_obj, ndims = 50) +
    ggtitle(paste("PCA Elbow Plot -", condition_name))
  
  print(p)
  dev.off()
  
  # Feature plots for top variable features
  pdf(file = paste0("105_integrate_samples_within_conditions/105_integrated_feature_plots_top_genes_", condition_name, ".pdf"), width = 15, height = 10)
  
  # Get variable features from the integrated assay
  DefaultAssay(seurat_obj) <- "integrated"
  top_features <- head(VariableFeatures(seurat_obj), 6)
  
  p <- FeaturePlot(seurat_obj, features = top_features, ncol = 3) +
    plot_annotation(title = paste("Top Variable Features -", condition_name))
  
  print(p)
  dev.off()
}

# Find markers for each integrated condition
cat("\nFinding markers for each integrated condition\n")

for (condition_name in names(integrated_seurat_list)) {
  cat("  Finding markers for", condition_name, "\n")
  
  seurat_obj <- integrated_seurat_list[[condition_name]]
  
  # Switch to RNA assay for marker finding
  DefaultAssay(seurat_obj) <- "RNA"
  
  # Find markers
  markers <- FindAllMarkers(seurat_obj, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
  
  # Save markers
  write.csv(markers, file = paste0("105_integrate_samples_within_conditions/105_integrated_markers_", condition_name, ".csv"), row.names = FALSE)
  
  # Get top 5 markers per cluster
  top_markers <- markers %>%
    group_by(cluster) %>%
    slice_max(n = 5, order_by = avg_log2FC)
  
  # Save top markers
  write.csv(top_markers, file = paste0("105_integrate_samples_within_conditions/105_integrated_top5_markers_", condition_name, ".csv"), row.names = FALSE)
  
  # Create heatmap of top markers
  if (nrow(top_markers) > 0) {
    pdf(file = paste0("105_integrate_samples_within_conditions/105_integrated_heatmap_top_markers_", condition_name, ".pdf"), width = 12, height = 10)
    
    # Switch back to integrated assay for heatmap
    DefaultAssay(seurat_obj) <- "integrated"
    
    top_marker_genes <- unique(top_markers$gene)
    p <- DoHeatmap(seurat_obj, features = top_marker_genes, size = 3) +
      ggtitle(paste("Top Markers Heatmap -", condition_name))
    
    print(p)
    dev.off()
  }
  
  cat("    Total markers found:", nrow(markers), "\n")
  cat("    Top markers per cluster saved\n")
}

# Save final integrated Seurat objects
cat("\nSaving final integrated Seurat objects\n")

for (condition_name in names(integrated_seurat_list)) {
  cat("  Saving", condition_name, "\n")
  saveRDS(integrated_seurat_list[[condition_name]], 
          file = paste0("105_integrate_samples_within_conditions/105_seurat_integrated_", condition_name, "_pipeline_complete.RDS"))
}

# Print final summary
cat("\nSample Integration within Conditions Summary:\n")
cat("=============================================\n")
print(integration_summary)

cat("\nSample integration within conditions analysis complete!\n")
cat("Results saved in: 105_integrate_samples_within_conditions/\n")
cat("Final integrated objects saved as: 105_seurat_integrated_[condition]_pipeline_complete.RDS\n")

cat("\nConditions processed:\n")
for (condition_name in names(integrated_seurat_list)) {
  cat("  -", condition_name, ":", ncol(integrated_seurat_list[[condition_name]]), "cells\n")
}

# Create comparison plots between integrated and non-integrated data (if step 104 was run)
cat("\nChecking for comparison with non-integrated data...\n")

if (dir.exists("104_merge_by_condition_and_pipeline")) {
  cat("Found step 104 results. Creating integration comparison plots...\n")
  
  # Load one condition from step 104 for comparison
  condition_to_compare <- names(integrated_seurat_list)[1]
  
  if (file.exists(paste0("104_merge_by_condition_and_pipeline/104_seurat_merged_", condition_to_compare, "_pipeline_complete.RDS"))) {
    cat("Creating comparison plot for", condition_to_compare, "\n")
    
    merged_seurat <- readRDS(paste0("104_merge_by_condition_and_pipeline/104_seurat_merged_", condition_to_compare, "_pipeline_complete.RDS"))
    integrated_seurat <- integrated_seurat_list[[condition_to_compare]]
    
    pdf(file = paste0("105_integrate_samples_within_conditions/105_integration_comparison_", condition_to_compare, ".pdf"), width = 15, height = 6)
    
    # Non-integrated UMAP by sample
    p1 <- DimPlot(merged_seurat, reduction = "umap", group.by = "sample_id", label = TRUE, repel = TRUE) +
      ggtitle(paste("Non-integrated - Samples -", condition_to_compare))
    
    # Integrated UMAP by sample
    p2 <- DimPlot(integrated_seurat, reduction = "umap", group.by = "sample_id", label = TRUE, repel = TRUE) +
      ggtitle(paste("Integrated - Samples -", condition_to_compare))
    
    # Feature plot showing integration effect
    p3 <- FeaturePlot(integrated_seurat, features = "nFeature_RNA", reduction = "umap") +
      ggtitle(paste("Integration Quality - nFeature_RNA -", condition_to_compare))
    
    combined_comparison <- p1 | p2 | p3
    print(combined_comparison)
    dev.off()
    
    cat("Integration comparison plot created\n")
  }
} else {
  cat("Step 104 results not found. Skipping comparison plots.\n")
}
