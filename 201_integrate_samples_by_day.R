library(dplyr)
library(Seurat)
library(patchwork)
library(here)
library(ggplot2)
library(dittoSeq)

# Create output directory - 201_integrate_samples_by_day if it doesn't exist
if (!dir.exists("201_integrate_samples_by_day")) dir.create("201_integrate_samples_by_day")

cat("Starting integration of samples by day\n")

# Load the processed data from step 103 (after doublet removal)
seurat_list_feature_count_filtered_mt_filtered <- readRDS(file = "103_doublet_calls_qc_and_rm/103_seurat_list_high_conf_doublets_removed_pipeline_rerun_w_cc_regressed.RDS")

# Define day groups based on sample names
# Day is the first number in the sample name (e.g., "2_2_1" -> day 2)
days <- list(
  day2 = c("2_2_1", "2_3_1", "2_3_2"),
  day3 = c("3_2_1", "3_3_1", "3_3_2"),
  day4 = c("4_2_1", "4_3_1", "4_3_2"),
  day5 = c("5_2_1", "5_3_1", "5_3_2")
)

# Initialize summary data for integration
integration_summary <- data.frame(
  day_name = character(),
  total_samples = integer(),
  total_cells = integer(),
  total_features = integer(),
  integration_features = integer(),
  anchors_found = integer(),
  stringsAsFactors = FALSE
)

# Process each day
for (day_name in names(days)) {
  cat("\n=== Processing", day_name, "===\n")
  
  # Get samples for this day
  day_samples <- days[[day_name]]
  cat("Samples for", day_name, ":", paste(day_samples, collapse = ", "), "\n")
  
  # Check which samples are available
  available_samples <- day_samples[day_samples %in% names(seurat_list_feature_count_filtered_mt_filtered)]
  cat("Available samples:", length(available_samples), "out of", length(day_samples), "\n")
  
  if (length(available_samples) == 0) {
    cat("  No samples available for", day_name, "- skipping\n")
    next
  }
  
  # Extract Seurat objects for this day
  day_seurat_objects <- seurat_list_feature_count_filtered_mt_filtered[available_samples]
  
  # Add sample_id metadata to each object
  for (i in 1:length(day_seurat_objects)) {
    day_seurat_objects[[i]]$sample_id <- names(day_seurat_objects)[i]
  }
  
  cat("  Processing", length(day_seurat_objects), "samples\n")
  
  # Calculate total cells and features
  total_cells <- sum(sapply(day_seurat_objects, ncol))
  total_features <- nrow(day_seurat_objects[[1]])  # All should have same features
  
  cat("  Total cells:", total_cells, "\n")
  cat("  Total features:", total_features, "\n")
  
  # Step 1: Normalize and identify variable features for each object
  cat("  Step 1: Normalizing and finding variable features\n")
  day_seurat_objects <- lapply(day_seurat_objects, function(x) {
    x <- NormalizeData(x, verbose = FALSE)
    x <- FindVariableFeatures(x, verbose = FALSE)
    return(x)
  })
  
  # Step 2: Select integration features
  cat("  Step 2: Selecting integration features\n")
  integration_features <- SelectIntegrationFeatures(object.list = day_seurat_objects, nfeatures = 5000)
  cat("    Number of integration features:", length(integration_features), "\n")
  
  # Step 3: Find integration anchors
  cat("  Step 3: Finding integration anchors\n")
  integration_anchors <- FindIntegrationAnchors(object.list = day_seurat_objects, 
                                               anchor.features = integration_features,
                                               reduction = "rpca",
                                               dims = 1:50)
  
  # Count anchors
  num_anchors <- nrow(integration_anchors@anchors)
  cat("    Number of integration anchors:", num_anchors, "\n")
  
  # Step 4: Integrate data
  cat("  Step 4: Integrating data\n")
  day_integrated <- IntegrateData(anchorset = integration_anchors, 
                                  dims = 1:50,
                                  verbose = FALSE)
  
  # Step 5: Run standard Seurat pipeline on integrated data
  cat("  Step 5: Running standard Seurat pipeline\n")
  
  # Switch to integrated assay
  DefaultAssay(day_integrated) <- "integrated"
  
  # Scale data and run PCA
  day_integrated <- ScaleData(day_integrated, verbose = FALSE)
  day_integrated <- RunPCA(day_integrated, npcs = 50, verbose = FALSE)
  
  # Find neighbors and clusters
  day_integrated <- FindNeighbors(day_integrated, dims = 1:50, verbose = FALSE)
  day_integrated <- FindClusters(day_integrated, resolution = 0.5, verbose = FALSE)
  
  # Run UMAP
  day_integrated <- RunUMAP(day_integrated, dims = 1:50, verbose = FALSE)
  
  cat("  Integration complete for", day_name, "\n")
  
  # Create summary plots
  cat("  Creating summary plots\n")
  
  pdf(file = paste0("201_integrate_samples_by_day/201_", day_name, "_summary_plots.pdf"), width = 20, height = 5)
  
  # UMAP by sample
  p1 <- DimPlot(day_integrated, reduction = "umap", group.by = "sample_id", label = TRUE, repel = TRUE) +
    ggtitle(paste("UMAP - By Sample -", day_name))
  
  # UMAP by cluster
  p2 <- DimPlot(day_integrated, reduction = "umap", group.by = "seurat_clusters", label = TRUE, repel = TRUE) +
    ggtitle(paste("UMAP - By Cluster -", day_name))
  
  # Feature plots for QC metrics
  p3 <- FeaturePlot(day_integrated, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3) +
    plot_annotation(title = paste("QC Metrics -", day_name))
  
  # Violin plots for QC metrics
  p4 <- VlnPlot(day_integrated, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3, group.by = "sample_id") +
    plot_annotation(title = paste("QC Metrics by Sample -", day_name))
  
  combined_plot <- p1 | p2
  print(combined_plot)
  
  print(p3)
  print(p4)
  
  dev.off()
  
  # Save integrated object
  saveRDS(day_integrated, file = paste0("201_integrate_samples_by_day/201_seurat_integrated_", day_name, "_pipeline_complete.RDS"))
  
  # Add to summary
  integration_summary <- rbind(integration_summary, data.frame(
    day_name = day_name,
    total_samples = length(available_samples),
    total_cells = total_cells,
    total_features = total_features,
    integration_features = length(integration_features),
    anchors_found = num_anchors,
    stringsAsFactors = FALSE
  ))
  
  cat("  Results saved for", day_name, "\n")
}

# Save integration summary
write.csv(integration_summary, file = "201_integrate_samples_by_day/201_integration_summary.csv", row.names = FALSE)

# Create overall summary plots
cat("\nCreating overall summary plots\n")

if (nrow(integration_summary) > 0) {
  pdf(file = "201_integrate_samples_by_day/201_overall_summary.pdf", width = 15, height = 10)
  
  # Total cells by day
  p1 <- ggplot(integration_summary, aes(x = day_name, y = total_cells)) +
    geom_bar(stat = "identity", fill = "steelblue", alpha = 0.7) +
    labs(title = "Total Cells by Day",
         x = "Day", y = "Number of Cells") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  
  # Integration anchors by day
  p2 <- ggplot(integration_summary, aes(x = day_name, y = anchors_found)) +
    geom_bar(stat = "identity", fill = "coral", alpha = 0.7) +
    labs(title = "Integration Anchors by Day",
         x = "Day", y = "Number of Anchors") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  
  # Samples per day
  p3 <- ggplot(integration_summary, aes(x = day_name, y = total_samples)) +
    geom_bar(stat = "identity", fill = "lightgreen", alpha = 0.7) +
    labs(title = "Samples per Day",
         x = "Day", y = "Number of Samples") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  
  combined_summary <- p1 | p2 | p3
  print(combined_summary)
  dev.off()
}

# Print final summary
cat("\nIntegration Summary:\n")
cat("===================\n")
print(integration_summary)

cat("\nIntegration by day analysis complete!\n")
cat("Results saved in: 201_integrate_samples_by_day/\n")
cat("Integrated objects saved as: 201_seurat_integrated_[day]_pipeline_complete.RDS\n")

cat("\nDays processed:\n")
for (i in 1:nrow(integration_summary)) {
  cat("  -", integration_summary$day_name[i], ": ", integration_summary$total_samples[i], "samples, ", 
      integration_summary$total_cells[i], "cells, ", integration_summary$anchors_found[i], "anchors\n")
}
