#!/usr/bin/env Rscript

# Remove specified clusters from Seurat object and reprocess
# Usage: Rscript remove_clusters_and_reprocess.R [sample_name] [clusters_to_remove]
# Example: Rscript remove_clusters_and_reprocess.R 1-2-1a_2-2-1 "0,1,2"
# Example: Rscript remove_clusters_and_reprocess.R 1-2-1a_2-2-1 "0"

library(sumoscrnaseq)
library(Seurat)
library(ggplot2)
library(patchwork)

# Get command line arguments
args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 2) {
  stop("Usage: Rscript remove_clusters_and_reprocess.R [sample_name] [clusters_to_remove]\n",
       "Example: Rscript remove_clusters_and_reprocess.R 1-2-1a_2-2-1 \"0,1,2\"\n",
       "Example: Rscript remove_clusters_and_reprocess.R 1-2-1a_2-2-1 \"0\"")
}

sample_name <- args[1]
clusters_to_remove <- args[2]

# Parse clusters to remove
clusters_to_remove <- as.character(unlist(strsplit(clusters_to_remove, ",")))
clusters_to_remove <- trimws(clusters_to_remove)  # Remove whitespace

cat("Sample:", sample_name, "\n")
cat("Clusters to remove:", paste(clusters_to_remove, collapse = ", "), "\n")

# Directory containing processed samples
processed_dir <- "output/processed_samples"
input_file <- file.path(processed_dir, paste0("processed_", sample_name, ".rds"))

# Check if input file exists
if (!file.exists(input_file)) {
  stop("Input file not found: ", input_file)
}

# Load the Seurat object
cat("Loading Seurat object from:", input_file, "\n")
seurat_obj <- readRDS(input_file)

# Check if seurat_clusters exists
if (!"seurat_clusters" %in% colnames(seurat_obj@meta.data)) {
  stop("seurat_clusters not found in metadata. Cannot remove clusters.")
}

# Get current clusters
current_clusters <- unique(seurat_obj@meta.data$seurat_clusters)
cat("Current clusters in the object:", paste(sort(current_clusters), collapse = ", "), "\n")

# Check if specified clusters exist
missing_clusters <- setdiff(clusters_to_remove, current_clusters)
if (length(missing_clusters) > 0) {
  cat("Warning: The following clusters were not found and will be ignored:", 
      paste(missing_clusters, collapse = ", "), "\n")
}

# Get clusters that actually exist
clusters_to_remove <- intersect(clusters_to_remove, current_clusters)

if (length(clusters_to_remove) == 0) {
  stop("No valid clusters to remove. Please check cluster names.")
}

# Count cells in clusters to be removed
cells_to_remove <- sum(seurat_obj@meta.data$seurat_clusters %in% clusters_to_remove)
total_cells <- ncol(seurat_obj)

cat("Cells in clusters to remove:", cells_to_remove, "out of", total_cells, "(", 
    round(cells_to_remove/total_cells*100, 1), "%)\n")

# Remove specified clusters
cat("Removing clusters:", paste(clusters_to_remove, collapse = ", "), "\n")
seurat_obj_filtered <- subset(seurat_obj, subset = !(seurat_clusters %in% clusters_to_remove))

cat("Cells remaining after filtering:", ncol(seurat_obj_filtered), "\n")

# Create output directory for filtered samples
filtered_dir <- "output/filtered_samples"
if (!dir.exists(filtered_dir)) dir.create(filtered_dir)

# Save the filtered object before reprocessing
filtered_file <- file.path(filtered_dir, paste0("filtered_", sample_name, "_removed_", 
                                               paste(clusters_to_remove, collapse = "_"), ".rds"))
saveRDS(seurat_obj_filtered, filtered_file)
cat("Filtered object saved to:", filtered_file, "\n")

# Create QC plots directory for filtered samples
qc_plot_dir <- "output/filtered_qc_plots"
if (!dir.exists(qc_plot_dir)) dir.create(qc_plot_dir)

# Run sumoscrnaseq processing on filtered object
cat("Running sumoscrnaseq processing on filtered object...\n")

# Run process_seurat
cat("  Running process_seurat...\n")
seurat_obj_processed <- sumoscrnaseq::process_seurat(seurat_obj_filtered)

# Run create_qc_plots and save all plots to a PDF
cat("  Creating QC plots...\n")
plot_file <- file.path(qc_plot_dir, paste0("qc_filtered_", sample_name, "_removed_", 
                                          paste(clusters_to_remove, collapse = "_"), ".pdf"))
sumoscrnaseq::create_qc_plots(seurat_obj_processed, output_file = plot_file)
cat("  QC plots saved to:", plot_file, "\n")

# Save the processed filtered object
processed_filtered_file <- file.path(filtered_dir, paste0("processed_filtered_", sample_name, "_removed_", 
                                                         paste(clusters_to_remove, collapse = "_"), ".rds"))
saveRDS(seurat_obj_processed, processed_filtered_file)
cat("Processed filtered object saved to:", processed_filtered_file, "\n")

# Create UMAP visualizations
cat("Creating UMAP visualizations...\n")

# Create UMAP plots directory
umap_dir <- file.path("output/filtered_umap_plots", paste0(sample_name, "_removed_", paste(clusters_to_remove, collapse = "_")))
if (!dir.exists(umap_dir)) dir.create(umap_dir, recursive = TRUE)

# Features to plot on UMAP
features_to_plot <- c("nCount_RNA", "nFeature_RNA", "S.Score", "G2M.Score", "Phase", "seurat_clusters")

# Create individual UMAP plots for each feature
for (feature in features_to_plot) {
  if (feature %in% colnames(seurat_obj_processed@meta.data)) {
    plot_file <- file.path(umap_dir, paste0("umap_", sample_name, "_", feature, ".png"))
    
    # Check if feature is discrete (character/factor) or continuous (numeric)
    feature_data <- seurat_obj_processed@meta.data[[feature]]
    is_discrete <- is.character(feature_data) || is.factor(feature_data) || 
                   (is.numeric(feature_data) && length(unique(feature_data)) <= 10)
    
    if (is_discrete || feature == "seurat_clusters") {
      # For discrete features, use DimPlot
      p <- DimPlot(seurat_obj_processed, reduction = "umap", group.by = feature, label = TRUE) +
        ggtitle(paste("UMAP -", feature)) +
        theme(plot.title = element_text(hjust = 0.5))
    } else {
      # For continuous features, use FeaturePlot
      p <- FeaturePlot(seurat_obj_processed, features = feature, reduction = "umap") +
        ggtitle(paste("UMAP -", feature)) +
        theme(plot.title = element_text(hjust = 0.5))
    }
    
    ggsave(plot_file, p, width = 8, height = 6, dpi = 300)
    cat("  UMAP plot saved:", plot_file, "\n")
  } else {
    cat("  Warning: Feature", feature, "not found in metadata\n")
  }
}

# Create combined UMAP plot with all features
cat("  Creating combined UMAP plot...\n")
combined_plot_file <- file.path(umap_dir, paste0("umap_combined_", sample_name, ".png"))

# Get available features
available_features <- features_to_plot[features_to_plot %in% colnames(seurat_obj_processed@meta.data)]

if (length(available_features) > 0) {
  # Create a grid of plots
  plot_list <- list()
  
  for (feature in available_features) {
    # Check if feature is discrete (character/factor) or continuous (numeric)
    feature_data <- seurat_obj_processed@meta.data[[feature]]
    is_discrete <- is.character(feature_data) || is.factor(feature_data) || 
                   (is.numeric(feature_data) && length(unique(feature_data)) <= 10)
    
    if (is_discrete || feature == "seurat_clusters") {
      p <- DimPlot(seurat_obj_processed, reduction = "umap", group.by = feature, label = TRUE) +
        ggtitle(feature) +
        theme(plot.title = element_text(hjust = 0.5, size = 10))
    } else {
      p <- FeaturePlot(seurat_obj_processed, features = feature, reduction = "umap") +
        ggtitle(feature) +
        theme(plot.title = element_text(hjust = 0.5, size = 10))
    }
    plot_list[[feature]] <- p
  }
  
  # Combine plots
  if (length(plot_list) <= 4) {
    combined_plot <- wrap_plots(plot_list, ncol = 2)
  } else {
    combined_plot <- wrap_plots(plot_list, ncol = 3)
  }
  
  ggsave(combined_plot_file, combined_plot, width = 16, height = 12, dpi = 300)
  cat("  Combined UMAP plot saved:", combined_plot_file, "\n")
}

cat("UMAP visualizations complete!\n")

# Create summary report
cat("Generating summary report...\n")

summary_report <- paste0(
  "Cluster Removal and Reprocessing Summary\n",
  "========================================\n",
  "Sample: ", sample_name, "\n",
  "Date: ", Sys.time(), "\n\n",
  
  "Original Object:\n",
  "  Total cells: ", total_cells, "\n",
  "  Original clusters: ", paste(sort(current_clusters), collapse = ", "), "\n\n",
  
  "Clusters Removed:\n",
  "  Clusters: ", paste(clusters_to_remove, collapse = ", "), "\n",
  "  Cells removed: ", cells_to_remove, " (", round(cells_to_remove/total_cells*100, 1), "%)\n\n",
  
  "Filtered Object:\n",
  "  Remaining cells: ", ncol(seurat_obj_filtered), "\n",
  "  Remaining clusters: ", paste(sort(unique(seurat_obj_filtered@meta.data$seurat_clusters)), collapse = ", "), "\n\n",
  
  "Output Files:\n",
  "  Filtered object: ", filtered_file, "\n",
  "  Processed filtered object: ", processed_filtered_file, "\n",
  "  QC plots: ", plot_file, "\n",
  "  UMAP plots directory: ", umap_dir, "\n\n",
  
  "Processing completed successfully!\n"
)

# Save summary report
summary_file <- file.path(filtered_dir, paste0("summary_", sample_name, "_removed_", 
                                              paste(clusters_to_remove, collapse = "_"), ".txt"))
writeLines(summary_report, summary_file)
cat("Summary report saved to:", summary_file, "\n")

# Print summary to console
cat("\n", summary_report, "\n")

cat("Cluster removal and reprocessing complete!\n") 