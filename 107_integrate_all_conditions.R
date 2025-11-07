library(dplyr)
library(Seurat)
library(patchwork)
library(here)
library(ggplot2)
library(dittoSeq)

# Load the processed data from step 103 (after high-confidence doublet removal)
seurat_list_high_conf_doublets_removed <- readRDS(file = "103_doublet_calls_qc_and_rm/103_seurat_list_high_conf_doublets_removed_pipeline_rerun_w_cc_regressed.RDS")

# Create output directory
if (!dir.exists("107_integrate_all_conditions")) dir.create("107_integrate_all_conditions")

cat("Starting integration of all conditions (excluding CHIR, TNKSi, UT, RACL)\n")
cat("Total samples available:", length(names(seurat_list_high_conf_doublets_removed)), "\n")

# Define conditions and their corresponding samples (day 3 samples across all conditions)
# Excluding CHIR, TNKSi, UT, and RACL (which are day 2 samples)
conditions <- list(
  condition_2_1 = c("2_2_1", "3_2_1", "4_2_1", "5_2_1"),
  condition_3_1 = c("2_3_1", "3_3_1", "4_3_1", "5_3_1"),
  condition_3_2 = c("2_3_2", "3_3_2", "4_3_2", "5_3_2")
)

# Collect all samples to integrate
all_samples_to_integrate <- unlist(conditions, use.names = FALSE)
cat("Samples to integrate:", paste(all_samples_to_integrate, collapse = ", "), "\n")

# Check which samples are available
available_samples <- all_samples_to_integrate[all_samples_to_integrate %in% names(seurat_list_high_conf_doublets_removed)]
missing_samples <- all_samples_to_integrate[!all_samples_to_integrate %in% names(seurat_list_high_conf_doublets_removed)]

if (length(missing_samples) > 0) {
  cat("Warning: Missing samples:", paste(missing_samples, collapse = ", "), "\n")
}

if (length(available_samples) < 2) {
  stop("Error: Need at least 2 samples for integration. Only found:", length(available_samples))
}

cat("Available samples for integration:", paste(available_samples, collapse = ", "), "\n")
cat("Total samples to integrate:", length(available_samples), "\n")

# Get Seurat objects for all samples
seurat_objects_all <- seurat_list_high_conf_doublets_removed[available_samples]

# Calculate pre-integration statistics
total_cells_before <- sum(sapply(seurat_objects_all, ncol))
cat("Total cells before integration:", total_cells_before, "\n")

# Add metadata to identify condition for each sample
for (sample_id in names(seurat_objects_all)) {
  seurat_objects_all[[sample_id]]$sample_id <- sample_id
  
  # Assign condition based on sample naming
  if (grepl("_2_1$", sample_id)) {
    seurat_objects_all[[sample_id]]$condition <- "condition_2_1"
  } else if (grepl("_3_1$", sample_id)) {
    seurat_objects_all[[sample_id]]$condition <- "condition_3_1"
  } else if (grepl("_3_2$", sample_id)) {
    seurat_objects_all[[sample_id]]$condition <- "condition_3_2"
  } else {
    seurat_objects_all[[sample_id]]$condition <- "unknown"
  }
  
  # Also add day information
  day_number <- gsub("_.*", "", sample_id)
  seurat_objects_all[[sample_id]]$day <- paste0("day", day_number)
}

cat("\n=== STEP 1: Normalizing and finding variable features ===\n")
start_time_step1 <- Sys.time()

seurat_objects_all <- lapply(seq_along(seurat_objects_all), function(i) {
  sample_name <- names(seurat_objects_all)[i]
  cat("  Processing sample", i, "of", length(seurat_objects_all), ":", sample_name, "\n")
  
  x <- seurat_objects_all[[i]]
  x <- NormalizeData(x, verbose = FALSE)
  x <- FindVariableFeatures(x, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
  
  return(x)
})
names(seurat_objects_all) <- available_samples

end_time_step1 <- Sys.time()
cat("Step 1 completed in:", difftime(end_time_step1, start_time_step1, units = "mins"), "minutes\n")

cat("\n=== STEP 2: Selecting integration features ===\n")
start_time_step2 <- Sys.time()

# Use 5000 features for better integration across conditions
integration_features <- SelectIntegrationFeatures(object.list = seurat_objects_all, nfeatures = 5000)
cat("Number of integration features:", length(integration_features), "\n")

end_time_step2 <- Sys.time()
cat("Step 2 completed in:", difftime(end_time_step2, start_time_step2, units = "mins"), "minutes\n")

cat("\n=== STEP 3: Preparing for integration (scaling and PCA) ===\n")
start_time_step3 <- Sys.time()

seurat_objects_all <- lapply(seq_along(seurat_objects_all), function(i) {
  sample_name <- names(seurat_objects_all)[i]
  cat("  Scaling and running PCA for sample", i, "of", length(seurat_objects_all), ":", sample_name, "\n")
  
  x <- seurat_objects_all[[i]]
  x <- ScaleData(x, features = integration_features, verbose = FALSE)
  x <- RunPCA(x, features = integration_features, npcs = 50, verbose = FALSE)
  
  return(x)
})
names(seurat_objects_all) <- available_samples

end_time_step3 <- Sys.time()
cat("Step 3 completed in:", difftime(end_time_step3, start_time_step3, units = "mins"), "minutes\n")

cat("\n=== STEP 4: Finding integration anchors ===\n")
cat("This step may take a significant amount of time and memory...\n")
start_time_step4 <- Sys.time()

integration_anchors <- FindIntegrationAnchors(
  object.list = seurat_objects_all,
  anchor.features = integration_features,
  reduction = "rpca",
  dims = 1:50,
  verbose = TRUE
)

cat("Number of integration anchors found:", length(integration_anchors@anchors$anchor1), "\n")

end_time_step4 <- Sys.time()
cat("Step 4 completed in:", difftime(end_time_step4, start_time_step4, units = "mins"), "minutes\n")

# Save anchors in case integration fails
cat("Saving integration anchors...\n")
saveRDS(integration_anchors, file = "107_integrate_all_conditions/107_integration_anchors.RDS")

cat("\n=== STEP 5: Integrating data ===\n")
cat("This is the most memory-intensive step...\n")
start_time_step5 <- Sys.time()

integrated_seurat <- IntegrateData(anchorset = integration_anchors, dims = 1:50, verbose = TRUE)

total_cells_after <- ncol(integrated_seurat)
cat("Total cells after integration:", total_cells_after, "\n")

end_time_step5 <- Sys.time()
cat("Step 5 completed in:", difftime(end_time_step5, start_time_step5, units = "mins"), "minutes\n")

# Save intermediate integrated object
cat("Saving intermediate integrated object...\n")
saveRDS(integrated_seurat, file = "107_integrate_all_conditions/107_seurat_integrated_intermediate.RDS")

cat("\n=== STEP 6: Running standard pipeline on integrated data ===\n")
start_time_step6 <- Sys.time()

# Switch to integrated assay
DefaultAssay(integrated_seurat) <- "integrated"

# Scale data and regress out cell cycle
cat("  Scaling data with cell cycle regression...\n")
integrated_seurat <- ScaleData(integrated_seurat, vars.to.regress = c("S.Score", "G2M.Score"), verbose = FALSE)

# Run PCA
cat("  Running PCA...\n")
integrated_seurat <- RunPCA(integrated_seurat, npcs = 50, verbose = FALSE)

# Find neighbors and clusters
cat("  Finding neighbors and clusters...\n")
integrated_seurat <- FindNeighbors(integrated_seurat, reduction = "pca", dims = 1:50, verbose = FALSE)
integrated_seurat <- FindClusters(integrated_seurat, resolution = 0.5, verbose = FALSE)

# Run UMAP
cat("  Running UMAP...\n")
integrated_seurat <- RunUMAP(integrated_seurat, reduction = "pca", dims = 1:50, verbose = FALSE)

cat("Clusters identified:", length(levels(integrated_seurat$seurat_clusters)), "\n")

end_time_step6 <- Sys.time()
cat("Step 6 completed in:", difftime(end_time_step6, start_time_step6, units = "mins"), "minutes\n")

cat("\n=== Creating integration summary ===\n")

# Create integration summary
integration_summary <- data.frame(
  analysis = "all_conditions_integrated",
  total_samples = length(available_samples),
  samples_integrated = paste(available_samples, collapse = ";"),
  total_cells_before_integration = total_cells_before,
  total_cells_after_integration = total_cells_after,
  integration_features = length(integration_features),
  integration_anchors = length(integration_anchors@anchors$anchor1),
  n_clusters = length(levels(integrated_seurat$seurat_clusters)),
  stringsAsFactors = FALSE
)

# Save integration summary
write.csv(integration_summary, file = "107_integrate_all_conditions/107_integration_summary.csv", row.names = FALSE)

# Create summary by condition
condition_summary <- data.frame(
  condition = names(table(integrated_seurat$condition)),
  n_cells = as.numeric(table(integrated_seurat$condition)),
  stringsAsFactors = FALSE
)
write.csv(condition_summary, file = "107_integrate_all_conditions/107_cells_per_condition.csv", row.names = FALSE)

# Create summary by sample
sample_summary <- data.frame(
  sample = names(table(integrated_seurat$sample_id)),
  n_cells = as.numeric(table(integrated_seurat$sample_id)),
  stringsAsFactors = FALSE
)
write.csv(sample_summary, file = "107_integrate_all_conditions/107_cells_per_sample.csv", row.names = FALSE)

cat("\n=== Creating QC plots ===\n")

# UMAP plots
cat("  Creating UMAP plots...\n")
pdf(file = "107_integrate_all_conditions/107_integrated_umap_plots.pdf", width = 24, height = 12)

# UMAP by clusters
p1 <- DimPlot(integrated_seurat, reduction = "umap", group.by = "seurat_clusters", label = TRUE, repel = TRUE) +
  ggtitle("UMAP - Clusters - All Conditions Integrated")

# UMAP by sample
p2 <- DimPlot(integrated_seurat, reduction = "umap", group.by = "sample_id", label = FALSE) +
  ggtitle("UMAP - Samples - All Conditions Integrated")

# UMAP by condition
p3 <- DimPlot(integrated_seurat, reduction = "umap", group.by = "condition", label = FALSE) +
  ggtitle("UMAP - Condition - All Conditions Integrated")

# UMAP by day
p4 <- DimPlot(integrated_seurat, reduction = "umap", group.by = "day", label = FALSE) +
  ggtitle("UMAP - Day - All Conditions Integrated")

combined_plot_1 <- (p1 | p2) / (p3 | p4)
print(combined_plot_1)
dev.off()

# Feature plots
cat("  Creating feature plots...\n")
pdf(file = "107_integrate_all_conditions/107_integrated_feature_plots.pdf", width = 18, height = 12)

# QC metrics
p1 <- FeaturePlot(integrated_seurat, features = "nFeature_RNA", reduction = "umap") +
  ggtitle("nFeature_RNA")

p2 <- FeaturePlot(integrated_seurat, features = "nCount_RNA", reduction = "umap") +
  ggtitle("nCount_RNA")

p3 <- FeaturePlot(integrated_seurat, features = "percent.mt", reduction = "umap") +
  ggtitle("Percent Mitochondrial")

# Cell cycle scores
p4 <- FeaturePlot(integrated_seurat, features = "S.Score", reduction = "umap") +
  ggtitle("S Phase Score")

p5 <- FeaturePlot(integrated_seurat, features = "G2M.Score", reduction = "umap") +
  ggtitle("G2M Phase Score")

combined_features <- (p1 | p2 | p3) / (p4 | p5 | plot_spacer())
print(combined_features)
dev.off()

# Violin plots for QC metrics by condition
cat("  Creating violin plots...\n")
pdf(file = "107_integrate_all_conditions/107_integrated_violin_plots_by_condition.pdf", width = 18, height = 6)

p <- VlnPlot(integrated_seurat, 
             features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), 
             group.by = "condition",
             ncol = 3,
             pt.size = 0) +
  plot_annotation(title = "QC Metrics by Condition - All Integrated")

print(p)
dev.off()

# Violin plots for QC metrics by sample
pdf(file = "107_integrate_all_conditions/107_integrated_violin_plots_by_sample.pdf", width = 20, height = 6)

p <- VlnPlot(integrated_seurat, 
             features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), 
             group.by = "sample_id",
             ncol = 3,
             pt.size = 0) +
  plot_annotation(title = "QC Metrics by Sample - All Integrated")

print(p)
dev.off()

# PCA plots
cat("  Creating PCA plots...\n")
pdf(file = "107_integrate_all_conditions/107_integrated_pca_plots.pdf", width = 20, height = 10)

# PCA by clusters
p1 <- DimPlot(integrated_seurat, reduction = "pca", group.by = "seurat_clusters", label = TRUE, repel = TRUE) +
  ggtitle("PCA - Clusters")

# PCA by sample
p2 <- DimPlot(integrated_seurat, reduction = "pca", group.by = "sample_id", label = FALSE) +
  ggtitle("PCA - Samples")

# PCA by condition
p3 <- DimPlot(integrated_seurat, reduction = "pca", group.by = "condition", label = FALSE) +
  ggtitle("PCA - Condition")

# PCA by day
p4 <- DimPlot(integrated_seurat, reduction = "pca", group.by = "day", label = FALSE) +
  ggtitle("PCA - Day")

combined_pca <- (p1 | p2) / (p3 | p4)
print(combined_pca)
dev.off()

# Elbow plot for PCA
cat("  Creating elbow plot...\n")
pdf(file = "107_integrate_all_conditions/107_integrated_elbow_plot.pdf", width = 10, height = 7)

p <- ElbowPlot(integrated_seurat, ndims = 50) +
  ggtitle("PCA Elbow Plot - All Conditions Integrated")

print(p)
dev.off()

# Top variable features
cat("  Creating top variable features plot...\n")
pdf(file = "107_integrate_all_conditions/107_integrated_top_variable_features.pdf", width = 18, height = 12)

DefaultAssay(integrated_seurat) <- "integrated"
top_features <- head(VariableFeatures(integrated_seurat), 9)

p <- FeaturePlot(integrated_seurat, features = top_features, ncol = 3) +
  plot_annotation(title = "Top Variable Features - All Conditions Integrated")

print(p)
dev.off()

cat("\n=== Finding markers for integrated clusters ===\n")
start_time_markers <- Sys.time()

# Switch to RNA assay for marker finding
DefaultAssay(integrated_seurat) <- "RNA"

cat("Finding all markers (this may take a while)...\n")
markers <- FindAllMarkers(integrated_seurat, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25, verbose = TRUE)

# Save all markers
write.csv(markers, file = "107_integrate_all_conditions/107_integrated_all_markers.csv", row.names = FALSE)

# Get top 5 markers per cluster
top5_markers <- markers %>%
  group_by(cluster) %>%
  slice_max(n = 5, order_by = avg_log2FC)

write.csv(top5_markers, file = "107_integrate_all_conditions/107_integrated_top5_markers.csv", row.names = FALSE)

# Get top 10 markers per cluster
top10_markers <- markers %>%
  group_by(cluster) %>%
  slice_max(n = 10, order_by = avg_log2FC)

write.csv(top10_markers, file = "107_integrate_all_conditions/107_integrated_top10_markers.csv", row.names = FALSE)

end_time_markers <- Sys.time()
cat("Marker finding completed in:", difftime(end_time_markers, start_time_markers, units = "mins"), "minutes\n")
cat("Total markers found:", nrow(markers), "\n")

# Create DotPlot of top markers
cat("  Creating DotPlot of top markers...\n")

DefaultAssay(integrated_seurat) <- "RNA"
top_marker_genes <- unique(top5_markers$gene)

if (length(top_marker_genes) > 0) {
  pdf(file = "107_integrate_all_conditions/107_integrated_dotplot_top_markers.pdf", width = 20, height = 12)
  
  p <- DotPlot(integrated_seurat, features = top_marker_genes) +
    coord_flip() +
    ggtitle("Top 5 Markers per Cluster - All Conditions Integrated") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  
  print(p)
  dev.off()
  
  # Also create a more condensed version with top 3 markers
  top3_marker_genes <- (top5_markers %>%
    group_by(cluster) %>%
    slice_max(n = 3, order_by = avg_log2FC))$gene %>%
    unique()
  
  pdf(file = "107_integrate_all_conditions/107_integrated_dotplot_top3_markers.pdf", width = 16, height = 10)
  
  p <- DotPlot(integrated_seurat, features = top3_marker_genes) +
    coord_flip() +
    ggtitle("Top 3 Markers per Cluster - All Conditions Integrated") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  
  print(p)
  dev.off()
}

cat("\n=== Saving final integrated Seurat object ===\n")
saveRDS(integrated_seurat, file = "107_integrate_all_conditions/107_seurat_integrated_all_conditions_complete.RDS")

# Print final summary
total_time <- difftime(Sys.time(), start_time_step1, units = "mins")

cat("\n")
cat("===========================================================\n")
cat("Integration of All Conditions Complete!\n")
cat("===========================================================\n")
cat("Total samples integrated:", length(available_samples), "\n")
cat("Total cells after integration:", total_cells_after, "\n")
cat("Total clusters identified:", length(levels(integrated_seurat$seurat_clusters)), "\n")
cat("Integration features used:", length(integration_features), "\n")
cat("Integration anchors found:", length(integration_anchors@anchors$anchor1), "\n")
cat("\nTotal runtime:", round(total_time, 2), "minutes\n")
cat("\nResults saved in: 107_integrate_all_conditions/\n")
cat("Final integrated object: 107_seurat_integrated_all_conditions_complete.RDS\n")
cat("===========================================================\n")

# Print sample distribution
cat("\nSample distribution:\n")
print(sample_summary)

cat("\nCondition distribution:\n")
print(condition_summary)

cat("\nIntegration analysis complete!\n")

