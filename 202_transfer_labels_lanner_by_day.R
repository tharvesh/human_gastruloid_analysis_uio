library(dplyr)
library(Seurat)
library(patchwork)
library(here)
library(ggplot2)
library(dittoSeq)

# Memory management functions
clear_memory <- function() {
  gc(verbose = FALSE)
  invisible()
}

log_memory_usage <- function(step_name) {
  # Get memory usage (works on both Windows and Unix systems)
  mem_usage <- tryCatch({
    if (.Platform$OS.type == "windows") {
      memory.size()
    } else {
      # For Unix systems, get memory usage from system
      mem_info <- system("ps -o rss= -p $PPID", intern = TRUE)
      as.numeric(mem_info[1]) / 1024  # Convert KB to MB
    }
  }, error = function(e) {
    "Unknown"
  })

  if (is.numeric(mem_usage)) {
    cat("  Memory usage after", step_name, ":", round(mem_usage, 2), "MB\n")
  } else {
    cat("  Memory usage after", step_name, ":", mem_usage, "\n")
  }
  clear_memory()
}

# Create output directory - 202_transfer_labels_lanner_by_day if it doesn't exist
if (!dir.exists("202_transfer_labels_lanner_by_day")) dir.create("202_transfer_labels_lanner_by_day")

cat("Starting label transfer using FindTransferAnchors and TransferData for day-based objects\n")
cat("Memory management enabled for 32GB system\n")

# Load the reference Seurat object with labels
cat("Loading reference Seurat object with labels...\n")
reference_seurat <- readRDS(file = "psd.R3.6.em.seurat.ob.rds")
log_memory_usage("loading reference object")

# Update Seurat object to current version
cat("  Updating Seurat object to current version...\n")
reference_seurat <- UpdateSeuratObject(reference_seurat)
log_memory_usage("updating reference object")

cat("Reference object information:\n")
cat("  Dimensions:", dim(reference_seurat), "\n")
cat("  Assays available:", names(reference_seurat@assays), "\n")
cat("  Metadata columns:", paste(colnames(reference_seurat@meta.data), collapse = " "), "\n")

# Prepare reference object for transfer by running PCA if not present
if (!"pca" %in% names(reference_seurat@reductions)) {
  cat("  Running PCA on reference object for transfer...\n")
  reference_seurat <- NormalizeData(reference_seurat, verbose = FALSE)
  reference_seurat <- FindVariableFeatures(reference_seurat, verbose = FALSE)
  reference_seurat <- ScaleData(reference_seurat, verbose = FALSE)
  reference_seurat <- RunPCA(reference_seurat, npcs = 50, verbose = FALSE)
  log_memory_usage("preparing reference object")
}

# Check for cell type labels in metadata
if ("rename_EML" %in% colnames(reference_seurat@meta.data)) {
  cat("  Cell type column found: rename_EML\n")
  label_column <- "rename_EML"
} else if ("cell_type" %in% colnames(reference_seurat@meta.data)) {
  cat("  Cell type column found: cell_type\n")
  label_column <- "cell_type"
} else if ("seurat_clusters" %in% colnames(reference_seurat@meta.data)) {
  cat("  Using seurat_clusters as cell type labels\n")
  label_column <- "seurat_clusters"
} else {
  # Look for other potential label columns
  potential_labels <- colnames(reference_seurat@meta.data)[grepl("type|cluster|label|class", colnames(reference_seurat@meta.data), ignore.case = TRUE)]
  if (length(potential_labels) > 0) {
    cat("  Potential label columns found:", paste(potential_labels, collapse = ", "), "\n")
    label_column <- potential_labels[1]
    cat("  Using", label_column, "as cell type labels\n")
  } else {
    stop("No suitable cell type label column found in reference object")
  }
}

# Get unique cell types in reference
reference_cell_types <- unique(reference_seurat@meta.data[[label_column]])
cat("  Reference cell types:", length(reference_cell_types), "\n")
cat("  Cell types:", paste(reference_cell_types, collapse = ", "), "\n")

# Define available days
available_days <- c("day2", "day3", "day4", "day5")

# Initialize summary data for label transfer
transfer_summary <- data.frame()

# Function to process label transfer for a given day
process_label_transfer <- function(day_name, assay_used = "RNA") {
  cat("\nProcessing day:", day_name, "with assay:", assay_used, "\n")
  
  # Clear memory before processing each day
  clear_memory()
  
  # Load query object from step 201
  query_file <- paste0("201_integrate_samples_by_day/201_seurat_integrated_", day_name, "_pipeline_complete.RDS")
  if (!file.exists(query_file)) {
    cat("  Warning: Query file not found:", query_file, "\n")
    return(NULL)
  }
  
  cat("  Loading integrated object from step 201\n")
  query_seurat <- readRDS(query_file)
  log_memory_usage("loading query object")
  
  cat("  Query object dimensions:", dim(query_seurat), "\n")
  cat("  Query object assays:", names(query_seurat@assays), "\n")
  
  # Prepare reference object for transfer
  cat("  Preparing reference object for transfer...\n")
  
  # Use RNA assay for both query and reference (default for label transfer)
  DefaultAssay(reference_seurat) <- "RNA"
  DefaultAssay(query_seurat) <- "RNA"
  assay_used <- "RNA"
  cat("  Using RNA assay for both query and reference (default for label transfer)\n")
  
  cat("  Using assay:", assay_used, "\n")
  
  # Find transfer anchors
  cat("  Finding transfer anchors...\n")
  transfer_anchors <- FindTransferAnchors(
    reference = reference_seurat,
    query = query_seurat,
    dims = 1:30,
    reference.reduction = "pca"
  )
  
  # Count anchors
  num_anchors <- nrow(transfer_anchors@anchors)
  cat("    Number of transfer anchors:", num_anchors, "\n")
  log_memory_usage("finding transfer anchors")
  
  # Transfer cell type labels
  cat("  Transferring cell type labels...\n")
  predictions <- TransferData(
    anchorset = transfer_anchors,
    refdata = reference_seurat@meta.data[[label_column]],
    dims = 1:30
  )
  
  # Add predictions to query object
  query_seurat <- AddMetaData(query_seurat, metadata = predictions)
  log_memory_usage("transferring labels")
  
  # Calculate transfer statistics
  total_cells <- ncol(query_seurat)
  predicted_cell_types <- length(unique(predictions$predicted.id))
  most_common_prediction <- names(sort(table(predictions$predicted.id), decreasing = TRUE))[1]
  prediction_confidence_mean <- round(mean(predictions$prediction.score.max, na.rm = TRUE), 3)
  
  # Prepare summary data
  summary_data <- data.frame(
    day_name = day_name,
    method = "integrated",
    assay = assay_used,
    total_cells = total_cells,
    transfer_anchors = num_anchors,
    predicted_cell_types = predicted_cell_types,
    most_common_prediction = most_common_prediction,
    prediction_confidence_mean = prediction_confidence_mean,
    stringsAsFactors = FALSE
  )
  
  cat("    Total cells:", total_cells, "\n")
  cat("    Predicted cell types:", predicted_cell_types, "\n")
  cat("    Most common prediction:", most_common_prediction, "\n")
  cat("    Mean prediction confidence:", prediction_confidence_mean, "\n")
  
  # Create comprehensive biological plots
  cat("  Creating comprehensive biological plots...\n")
  
  # Create day-specific output directory
  day_output_dir <- paste0("202_transfer_labels_lanner_by_day/", day_name, "/")
  if (!dir.exists(day_output_dir)) dir.create(day_output_dir, recursive = TRUE)
  
  # 1. UMAP by predicted cell types
  pdf(file = paste0(day_output_dir, "202_umap_predicted_celltypes_", day_name, "_", assay_used, ".pdf"), width = 12, height = 8)
  p1 <- DimPlot(query_seurat, reduction = "umap", group.by = "predicted.id", label = TRUE, repel = TRUE, pt.size = 0.5) +
    ggtitle(paste("UMAP - Predicted Cell Types -", day_name, "(", assay_used, ")")) +
    theme(legend.position = "right", legend.text = element_text(size = 8))
  print(p1)
  dev.off()
  
  # 2. UMAP by prediction confidence
  pdf(file = paste0(day_output_dir, "202_umap_prediction_confidence_", day_name, "_", assay_used, ".pdf"), width = 12, height = 8)
  p2 <- FeaturePlot(query_seurat, features = "prediction.score.max", reduction = "umap", pt.size = 0.5) +
    ggtitle(paste("UMAP - Prediction Confidence -", day_name, "(", assay_used, ")")) +
    scale_color_viridis_c(name = "Confidence")
  print(p2)
  dev.off()
  
  # 3. UMAP by original clusters
  pdf(file = paste0(day_output_dir, "202_umap_original_clusters_", day_name, "_", assay_used, ".pdf"), width = 12, height = 8)
  p3 <- DimPlot(query_seurat, reduction = "umap", group.by = "seurat_clusters", label = TRUE, repel = TRUE, pt.size = 0.5) +
    ggtitle(paste("UMAP - Original Clusters -", day_name, "(", assay_used, ")")) +
    theme(legend.position = "right")
  print(p3)
  dev.off()
  
  # 4. UMAP by sample
  pdf(file = paste0(day_output_dir, "202_umap_by_sample_", day_name, "_", assay_used, ".pdf"), width = 12, height = 8)
  p4 <- DimPlot(query_seurat, reduction = "umap", group.by = "sample_id", label = TRUE, repel = TRUE, pt.size = 0.5) +
    ggtitle(paste("UMAP - By Sample -", day_name, "(", assay_used, ")")) +
    theme(legend.position = "right")
  print(p4)
  dev.off()
  
  # 5. Cell types per cluster heatmap
  pdf(file = paste0(day_output_dir, "202_celltypes_per_cluster_heatmap_", day_name, "_", assay_used, ".pdf"), width = 14, height = 10)
  
  # Create contingency table
  cluster_celltype_table <- table(query_seurat$seurat_clusters, query_seurat$predicted.id)
  cluster_celltype_df <- as.data.frame(cluster_celltype_table)
  colnames(cluster_celltype_df) <- c("Cluster", "CellType", "Count")
  
  # Convert to proportions
  cluster_totals <- rowSums(cluster_celltype_table)
  cluster_celltype_df$Proportion <- cluster_celltype_df$Count / cluster_totals[cluster_celltype_df$Cluster]
  
  p5 <- ggplot(cluster_celltype_df, aes(x = Cluster, y = CellType, fill = Proportion)) +
    geom_tile() +
    scale_fill_viridis_c(name = "Proportion") +
    labs(title = paste("Cell Types per Cluster -", day_name, "(", assay_used, ")"),
         x = "Cluster", y = "Predicted Cell Type") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          axis.text.y = element_text(size = 8))
  print(p5)
  dev.off()
  
  # 6. Cell type distribution bar plot
  pdf(file = paste0(day_output_dir, "202_celltype_distribution_", day_name, "_", assay_used, ".pdf"), width = 14, height = 8)
  
  celltype_counts <- table(query_seurat$predicted.id)
  celltype_df <- data.frame(
    CellType = names(celltype_counts),
    Count = as.numeric(celltype_counts),
    Proportion = as.numeric(celltype_counts) / sum(celltype_counts)
  )
  
  p6 <- ggplot(celltype_df, aes(x = reorder(CellType, Count), y = Count)) +
    geom_bar(stat = "identity", fill = "steelblue", alpha = 0.7) +
    coord_flip() +
    labs(title = paste("Cell Type Distribution -", day_name, "(", assay_used, ")"),
         x = "Predicted Cell Type", y = "Number of Cells") +
    theme_minimal() +
    theme(axis.text.y = element_text(size = 8))
  print(p6)
  dev.off()
  
  # 7. Prediction confidence by cell type
  pdf(file = paste0(day_output_dir, "202_confidence_by_celltype_", day_name, "_", assay_used, ".pdf"), width = 14, height = 8)
  
  confidence_df <- data.frame(
    CellType = query_seurat$predicted.id,
    Confidence = query_seurat$prediction.score.max
  )
  
  p7 <- ggplot(confidence_df, aes(x = reorder(CellType, Confidence, median), y = Confidence)) +
    geom_violin(aes(fill = CellType), alpha = 0.7) +
    geom_boxplot(width = 0.1, alpha = 0.5) +
    labs(title = paste("Prediction Confidence by Cell Type -", day_name, "(", assay_used, ")"),
         x = "Predicted Cell Type", y = "Prediction Confidence") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
          legend.position = "none")
  print(p7)
  dev.off()
  
  # 8. Sample composition by cell type
  pdf(file = paste0(day_output_dir, "202_sample_composition_", day_name, "_", assay_used, ".pdf"), width = 14, height = 8)
  
  sample_celltype_table <- table(query_seurat$sample_id, query_seurat$predicted.id)
  sample_celltype_df <- as.data.frame(sample_celltype_table)
  colnames(sample_celltype_df) <- c("Sample", "CellType", "Count")
  
  # Convert to proportions
  sample_totals <- rowSums(sample_celltype_table)
  sample_celltype_df$Proportion <- sample_celltype_df$Count / sample_totals[sample_celltype_df$Sample]
  
  p8 <- ggplot(sample_celltype_df, aes(x = Sample, y = Proportion, fill = CellType)) +
    geom_bar(stat = "identity", position = "stack") +
    labs(title = paste("Sample Composition by Cell Type -", day_name, "(", assay_used, ")"),
         x = "Sample", y = "Proportion of Cells") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          legend.text = element_text(size = 8))
  print(p8)
  dev.off()
  
  # Create prediction confidence distribution plot
  pdf(file = paste0(day_output_dir, "202_prediction_confidence_distribution_", day_name, "_", assay_used, ".pdf"), width = 12, height = 8)
  
  # Prediction confidence distribution
  p1_conf <- ggplot(data.frame(confidence = predictions$prediction.score.max), aes(x = confidence)) +
    geom_histogram(bins = 30, fill = "steelblue", alpha = 0.7) +
    labs(title = paste("Prediction Confidence Distribution -", day_name),
         x = "Prediction Score", y = "Count") +
    theme_minimal()
  
  print(p1_conf)
  dev.off()
  
  # Cell type prediction counts
  pdf(file = paste0(day_output_dir, "202_predicted_celltype_counts_", day_name, "_", assay_used, ".pdf"), width = 12, height = 8)
  
  prediction_counts <- table(predictions$predicted.id)
  prediction_df <- data.frame(
    cell_type = names(prediction_counts),
    count = as.numeric(prediction_counts)
  )
  
  p2_conf <- ggplot(prediction_df, aes(x = reorder(cell_type, count), y = count)) +
    geom_bar(stat = "identity", fill = "coral", alpha = 0.7) +
    coord_flip() +
    labs(title = paste("Predicted Cell Type Counts -", day_name),
         x = "Cell Type", y = "Count") +
    theme_minimal()
  print(p2_conf)
  dev.off()
  
  # Create detailed prediction table
  prediction_table <- data.frame(
    cell_id = rownames(predictions),
    predicted_cell_type = predictions$predicted.id,
    prediction_score = predictions$prediction.score.max,
    stringsAsFactors = FALSE
  )
  
  write.csv(prediction_table, file = paste0(day_output_dir, "202_detailed_predictions_", day_name, "_", assay_used, ".csv"), row.names = FALSE)
  
  # Save updated query object with transferred labels
  saveRDS(query_seurat, file = paste0(day_output_dir, "202_seurat_with_transferred_labels_", day_name, "_", assay_used, ".RDS"))
  
  # Clear query object to free memory
  rm(query_seurat)
  rm(predictions)
  log_memory_usage("saving results")
  
  cat("    Plots and predictions saved for", day_name, "with", assay_used, "assay\n")
  
  # Return summary row
  return(summary_data)
}

# Process each day
for (day_name in available_days) {
  # Check if the day file exists
  day_file <- paste0("201_integrate_samples_by_day/201_seurat_integrated_", day_name, "_pipeline_complete.RDS")
  if (file.exists(day_file)) {
    summary_row <- process_label_transfer(day_name, "RNA")
    if (!is.null(summary_row)) {
      transfer_summary <- rbind(transfer_summary, summary_row)
    }
  } else {
    cat("  Warning: Day file not found:", day_file, "\n")
  }
}

# Save transfer summary
write.csv(transfer_summary, file = "202_transfer_labels_lanner_by_day/202_transfer_summary.csv", row.names = FALSE)

# Create overall summary plots
cat("\nCreating overall summary plots...\n")
clear_memory()

if (nrow(transfer_summary) > 0) {
  # Transfer anchors by day
  pdf(file = "202_transfer_labels_lanner_by_day/202_transfer_anchors_by_day.pdf", width = 12, height = 8)
  p1 <- ggplot(transfer_summary, aes(x = day_name, y = transfer_anchors)) +
    geom_bar(stat = "identity", fill = "steelblue", alpha = 0.7) +
    labs(title = "Transfer Anchors by Day",
         x = "Day", y = "Number of Anchors") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  print(p1)
  dev.off()
  
  # Prediction confidence by day
  pdf(file = "202_transfer_labels_lanner_by_day/202_prediction_confidence_by_day.pdf", width = 12, height = 8)
  p2 <- ggplot(transfer_summary, aes(x = day_name, y = prediction_confidence_mean)) +
    geom_bar(stat = "identity", fill = "coral", alpha = 0.7) +
    labs(title = "Mean Prediction Confidence by Day",
         x = "Day", y = "Mean Prediction Score") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  print(p2)
  dev.off()
  
  # Number of predicted cell types by day
  pdf(file = "202_transfer_labels_lanner_by_day/202_celltypes_by_day.pdf", width = 12, height = 8)
  p3 <- ggplot(transfer_summary, aes(x = day_name, y = predicted_cell_types)) +
    geom_bar(stat = "identity", fill = "lightgreen", alpha = 0.7) +
    labs(title = "Number of Predicted Cell Types by Day",
         x = "Day", y = "Number of Cell Types") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  print(p3)
  dev.off()
  
  # Clear plot objects
  rm(p1, p2, p3)
  log_memory_usage("creating summary plots")
}

# Print final summary
cat("\nLabel Transfer Summary by Day:\n")
cat("==============================\n")
print(transfer_summary)

cat("\nLabel transfer analysis by day complete!\n")
cat("Results saved in: 202_transfer_labels_lanner_by_day/\n")
cat("Updated objects saved as: 202_seurat_with_transferred_labels_[day]_[assay].RDS\n")

cat("\nDays processed:\n")
for (i in 1:nrow(transfer_summary)) {
  cat("  -", transfer_summary$day_name[i], ": ", transfer_summary$total_cells[i], "cells, ", 
      transfer_summary$predicted_cell_types[i], "cell types, ", 
      transfer_summary$transfer_anchors[i], "anchors\n")
}
