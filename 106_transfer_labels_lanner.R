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

# Create output directory - 106_transfer_labels_lanner if it doesn't exist
if (!dir.exists("106_transfer_labels_lanner")) dir.create("106_transfer_labels_lanner")

cat("Starting label transfer using FindTransferAnchors and TransferData\n")
cat("Memory management enabled for 32GB system\n")

# Load the reference Seurat object with labels
cat("Loading reference Seurat object with labels...\n")
reference_seurat <- readRDS(file = "psd.R3.6.em.seurat.ob.rds")

# Update Seurat object to current version if needed
if (packageVersion("Seurat") >= "5.0.0") {
  cat("  Updating Seurat object to current version...\n")
  reference_seurat <- UpdateSeuratObject(reference_seurat)
}

log_memory_usage("loading reference object")

# Check the structure of the reference object
cat("Reference object information:\n")
cat("  Dimensions:", dim(reference_seurat), "\n")
cat("  Assays available:", names(reference_seurat@assays), "\n")
cat("  Metadata columns:", colnames(reference_seurat@meta.data), "\n")

# Reduce reference object size if needed
if (ncol(reference_seurat) > 50000) {
  cat("  Reference object is large (", ncol(reference_seurat), "cells). Subsampling to 50,000 cells for memory efficiency...\n")
  reference_seurat <- subset(reference_seurat, cells = sample(colnames(reference_seurat), 50000))
  log_memory_usage("subsampling reference object")
}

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

# Load the query objects from step 104 (merged) and step 105 (integrated)
cat("\nLoading query objects from steps 104 and 105...\n")

# Check which step results are available
step_104_available <- dir.exists("104_merge_by_condition_and_pipeline")
step_105_available <- dir.exists("105_integrate_samples_within_conditions")

if (!step_104_available && !step_105_available) {
  stop("Neither step 104 nor step 105 results found. Please run those scripts first.")
}

# Define conditions
conditions <- list(
  condition_2_1 = c("2_2_1", "3_2_1", "4_2_1", "5_2_1"),
  condition_3_1 = c("2_3_1", "3_3_1", "4_3_1", "5_3_1"),
  condition_3_2 = c("2_3_2", "3_3_2", "4_3_2", "5_3_2")
)

# Initialize summary data for label transfer
transfer_summary <- data.frame()

# Function to process label transfer for a given assay
process_label_transfer <- function(condition_name, assay_used = "RNA", step_source = "step105") {
  cat("\nProcessing condition:", condition_name, "with assay:", assay_used, "from", step_source, "\n")
  
  # Clear memory before processing each condition
  clear_memory()
  
  # Load query object based on step_source
  query_seurat <- NULL
  method_used <- ""
  
  if (step_source == "step105") {
    step_105_file <- paste0("105_integrate_samples_within_conditions/105_seurat_integrated_", condition_name, "_pipeline_complete.RDS")
    if (file.exists(step_105_file)) {
      cat("  Loading integrated object from step 105\n")
      query_seurat <- readRDS(step_105_file)
      method_used <- "integrated"
      log_memory_usage("loading query object")
    } else {
      stop("Step 105 file not found: ", step_105_file)
    }
  } else if (step_source == "step104") {
    step_104_file <- paste0("104_merge_by_condition_and_pipeline/104_seurat_merged_", condition_name, "_pipeline_complete.RDS")
    if (file.exists(step_104_file)) {
      cat("  Loading merged object from step 104\n")
      query_seurat <- readRDS(step_104_file)
      method_used <- "merged"
      log_memory_usage("loading query object")
    } else {
      stop("Step 104 file not found: ", step_104_file)
    }
  }
  
  if (is.null(query_seurat)) {
    cat("  Warning: No query object found for condition", condition_name, "\n")
    next
  }
  
  # Check if query object is too large and subsample if needed
  if (ncol(query_seurat) > 30000) {
    cat("  Query object is large (", ncol(query_seurat), "cells). Subsampling to 30,000 cells for memory efficiency...\n")
    query_seurat <- subset(query_seurat, cells = sample(colnames(query_seurat), 30000))
    log_memory_usage("subsampling query object")
  }
  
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
  
  num_anchors <- nrow(transfer_anchors@anchors)
  cat("    Number of transfer anchors:", num_anchors, "\n")
  log_memory_usage("finding transfer anchors")
  
  # Transfer data
  cat("  Transferring cell type labels...\n")
  predictions <- TransferData(
    anchorset = transfer_anchors,
    refdata = reference_seurat@meta.data[[label_column]],
    dims = 1:30
  )
  
  # Clear transfer anchors to free memory
  rm(transfer_anchors)
  log_memory_usage("transferring labels")
  
  # Add predictions to query object
  query_seurat <- AddMetaData(query_seurat, metadata = predictions)
  
  # Calculate transfer statistics
  total_cells <- ncol(query_seurat)
  predicted_cell_types <- length(unique(predictions$predicted.id))
  most_common_prediction <- names(sort(table(predictions$predicted.id), decreasing = TRUE))[1]
  prediction_confidence_mean <- round(mean(predictions$prediction.score.max, na.rm = TRUE), 3)
  
  # Prepare summary data
  summary_data <- data.frame(
    condition_name = condition_name,
    method = method_used,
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
  
  # Create step-specific output directory
  step_output_dir <- paste0("106_transfer_labels_lanner/", step_source, "/")
  if (!dir.exists(step_output_dir)) dir.create(step_output_dir, recursive = TRUE)
  
  # 1. UMAP by predicted cell types
  pdf(file = paste0(step_output_dir, "106_umap_predicted_celltypes_", condition_name, "_", method_used, "_", assay_used, ".pdf"), width = 12, height = 8)
  p1 <- DimPlot(query_seurat, reduction = "umap", group.by = "predicted.id", label = TRUE, repel = TRUE, pt.size = 0.5) +
    ggtitle(paste("UMAP - Predicted Cell Types -", condition_name, "(", method_used, ",", assay_used, ")")) +
    theme(legend.position = "right", legend.text = element_text(size = 8))
  print(p1)
  dev.off()
  
  # 2. UMAP by prediction confidence
  pdf(file = paste0(step_output_dir, "106_umap_prediction_confidence_", condition_name, "_", method_used, "_", assay_used, ".pdf"), width = 12, height = 8)
  p2 <- FeaturePlot(query_seurat, features = "prediction.score.max", reduction = "umap", pt.size = 0.5) +
    ggtitle(paste("UMAP - Prediction Confidence -", condition_name, "(", method_used, ",", assay_used, ")")) +
    scale_color_viridis_c(name = "Confidence")
  print(p2)
  dev.off()
  
  # 3. UMAP by original clusters
  pdf(file = paste0(step_output_dir, "106_umap_original_clusters_", condition_name, "_", method_used, "_", assay_used, ".pdf"), width = 12, height = 8)
  p3 <- DimPlot(query_seurat, reduction = "umap", group.by = "seurat_clusters", label = TRUE, repel = TRUE, pt.size = 0.5) +
    ggtitle(paste("UMAP - Original Clusters -", condition_name, "(", method_used, ",", assay_used, ")")) +
    theme(legend.position = "right")
  print(p3)
  dev.off()
  
  # 4. UMAP by sample
  pdf(file = paste0(step_output_dir, "106_umap_by_sample_", condition_name, "_", method_used, "_", assay_used, ".pdf"), width = 12, height = 8)
  p4 <- DimPlot(query_seurat, reduction = "umap", group.by = "sample_id", label = TRUE, repel = TRUE, pt.size = 0.5) +
    ggtitle(paste("UMAP - By Sample -", condition_name, "(", method_used, ",", assay_used, ")")) +
    theme(legend.position = "right")
  print(p4)
  dev.off()
  
  # 5. Cell types per cluster heatmap
  pdf(file = paste0(step_output_dir, "106_celltypes_per_cluster_heatmap_", condition_name, "_", method_used, "_", assay_used, ".pdf"), width = 14, height = 10)
  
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
    labs(title = paste("Cell Types per Cluster -", condition_name, "(", method_used, ",", assay_used, ")"),
         x = "Cluster", y = "Predicted Cell Type") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          axis.text.y = element_text(size = 8))
  print(p5)
  dev.off()
  
  # 6. Cell type distribution bar plot
  pdf(file = paste0(step_output_dir, "106_celltype_distribution_", condition_name, "_", method_used, "_", assay_used, ".pdf"), width = 14, height = 8)
  
  celltype_counts <- table(query_seurat$predicted.id)
  celltype_df <- data.frame(
    CellType = names(celltype_counts),
    Count = as.numeric(celltype_counts),
    Proportion = as.numeric(celltype_counts) / sum(celltype_counts)
  )
  
  p6 <- ggplot(celltype_df, aes(x = reorder(CellType, Count), y = Count)) +
    geom_bar(stat = "identity", fill = "steelblue", alpha = 0.7) +
    coord_flip() +
    labs(title = paste("Cell Type Distribution -", condition_name, "(", method_used, ",", assay_used, ")"),
         x = "Predicted Cell Type", y = "Number of Cells") +
    theme_minimal() +
    theme(axis.text.y = element_text(size = 8))
  print(p6)
  dev.off()
  
  # 7. Prediction confidence by cell type
  pdf(file = paste0(step_output_dir, "106_confidence_by_celltype_", condition_name, "_", method_used, "_", assay_used, ".pdf"), width = 14, height = 8)
  
  confidence_df <- data.frame(
    CellType = query_seurat$predicted.id,
    Confidence = query_seurat$prediction.score.max
  )
  
  p7 <- ggplot(confidence_df, aes(x = reorder(CellType, Confidence, median), y = Confidence)) +
    geom_violin(aes(fill = CellType), alpha = 0.7) +
    geom_boxplot(width = 0.1, alpha = 0.5) +
    labs(title = paste("Prediction Confidence by Cell Type -", condition_name, "(", method_used, ",", assay_used, ")"),
         x = "Predicted Cell Type", y = "Prediction Confidence") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
          legend.position = "none")
  print(p7)
  dev.off()
  
  # 8. Sample composition by cell type
  pdf(file = paste0(step_output_dir, "106_sample_composition_", condition_name, "_", method_used, "_", assay_used, ".pdf"), width = 14, height = 8)
  
  sample_celltype_table <- table(query_seurat$sample_id, query_seurat$predicted.id)
  sample_celltype_df <- as.data.frame(sample_celltype_table)
  colnames(sample_celltype_df) <- c("Sample", "CellType", "Count")
  
  # Convert to proportions
  sample_totals <- rowSums(sample_celltype_table)
  sample_celltype_df$Proportion <- sample_celltype_df$Count / sample_totals[sample_celltype_df$Sample]
  
  p8 <- ggplot(sample_celltype_df, aes(x = Sample, y = Proportion, fill = CellType)) +
    geom_bar(stat = "identity", position = "stack") +
    labs(title = paste("Sample Composition by Cell Type -", condition_name, "(", method_used, ",", assay_used, ")"),
         x = "Sample", y = "Proportion of Cells") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          legend.text = element_text(size = 8))
  print(p8)
  dev.off()
  
  # Create confusion matrix plot
  pdf(file = paste0(step_output_dir, "106_prediction_confidence_distribution_", condition_name, "_", method_used, "_", assay_used, ".pdf"), width = 12, height = 8)
  
  # Prediction confidence distribution
  p1 <- ggplot(data.frame(confidence = predictions$prediction.score.max), aes(x = confidence)) +
    geom_histogram(bins = 30, fill = "steelblue", alpha = 0.7) +
    labs(title = paste("Prediction Confidence Distribution -", condition_name),
         x = "Prediction Score", y = "Count") +
    theme_minimal()
  
  # Cell type prediction counts
  prediction_counts <- table(predictions$predicted.id)
  prediction_df <- data.frame(
    cell_type = names(prediction_counts),
    count = as.numeric(prediction_counts)
  )
  
  p2 <- ggplot(prediction_df, aes(x = reorder(cell_type, count), y = count)) +
    geom_bar(stat = "identity", fill = "coral", alpha = 0.7) +
    coord_flip() +
    labs(title = paste("Predicted Cell Type Counts -", condition_name),
         x = "Cell Type", y = "Count") +
    theme_minimal()
  
  print(p1)
  dev.off()
  
  # Cell type prediction counts
  pdf(file = paste0(step_output_dir, "106_predicted_celltype_counts_", condition_name, "_", method_used, "_", assay_used, ".pdf"), width = 12, height = 8)
  print(p2)
  dev.off()
  
  # Create detailed prediction table
  prediction_table <- data.frame(
    cell_id = rownames(predictions),
    predicted_cell_type = predictions$predicted.id,
    prediction_score = predictions$prediction.score.max,
    stringsAsFactors = FALSE
  )
  
  write.csv(prediction_table, file = paste0("106_transfer_labels_lanner/106_detailed_predictions_", condition_name, "_", method_used, ".csv"), row.names = FALSE)
  
  # Save updated query object with transferred labels
  saveRDS(query_seurat, file = paste0("106_transfer_labels_lanner/106_seurat_with_transferred_labels_", condition_name, "_", method_used, "_", assay_used, ".RDS"))
  
  # Clear query object to free memory
  rm(query_seurat)
  rm(predictions)
  log_memory_usage("saving results")
  
  cat("    Plots and predictions saved for", condition_name, "with", assay_used, "assay\n")
  
  # Return summary row
  return(summary_data)
}

# Process each condition with both step 104 and step 105 inputs
for (condition_name in names(conditions)) {
  # Process with step 105 (integrated) data
  if (step_105_available) {
    step_105_file <- paste0("105_integrate_samples_within_conditions/105_seurat_integrated_", condition_name, "_pipeline_complete.RDS")
    if (file.exists(step_105_file)) {
      cat("\n=== Processing", condition_name, "from STEP 105 (integrated) ===\n")
      summary_row <- process_label_transfer(condition_name, "RNA", "step105")
      transfer_summary <- rbind(transfer_summary, summary_row)
    }
  }
  
  # Process with step 104 (merged) data
  if (step_104_available) {
    step_104_file <- paste0("104_merge_by_condition_and_pipeline/104_seurat_merged_", condition_name, "_pipeline_complete.RDS")
    if (file.exists(step_104_file)) {
      cat("\n=== Processing", condition_name, "from STEP 104 (merged) ===\n")
      summary_row <- process_label_transfer(condition_name, "RNA", "step104")
      transfer_summary <- rbind(transfer_summary, summary_row)
    }
  }
}

# Save transfer summary
write.csv(transfer_summary, file = "106_transfer_labels_lanner/106_transfer_summary.csv", row.names = FALSE)

# Create overall summary plots
cat("\nCreating overall summary plots...\n")
clear_memory()

if (nrow(transfer_summary) > 0) {
  # Transfer anchors by condition and assay
  pdf(file = "106_transfer_labels_lanner/106_transfer_anchors_by_condition_assay.pdf", width = 12, height = 8)
  p1 <- ggplot(transfer_summary, aes(x = condition_name, y = transfer_anchors, fill = interaction(method, assay))) +
    geom_bar(stat = "identity", position = "dodge") +
    labs(title = "Transfer Anchors by Condition and Assay",
         x = "Condition", y = "Number of Anchors", fill = "Method.Assay") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  print(p1)
  dev.off()
  
  # Prediction confidence by condition and assay
  pdf(file = "106_transfer_labels_lanner/106_prediction_confidence_by_condition_assay.pdf", width = 12, height = 8)
  p2 <- ggplot(transfer_summary, aes(x = condition_name, y = prediction_confidence_mean, fill = interaction(method, assay))) +
    geom_bar(stat = "identity", position = "dodge") +
    labs(title = "Mean Prediction Confidence by Condition and Assay",
         x = "Condition", y = "Mean Prediction Score", fill = "Method.Assay") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  print(p2)
  dev.off()
  
  # Number of predicted cell types by condition and assay
  pdf(file = "106_transfer_labels_lanner/106_celltypes_by_condition_assay.pdf", width = 12, height = 8)
  p3 <- ggplot(transfer_summary, aes(x = condition_name, y = predicted_cell_types, fill = interaction(method, assay))) +
    geom_bar(stat = "identity", position = "dodge") +
    labs(title = "Number of Predicted Cell Types by Condition and Assay",
         x = "Condition", y = "Number of Cell Types", fill = "Method.Assay") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  print(p3)
  dev.off()
  
  # Clear plot objects
  rm(p1, p2, p3)
  log_memory_usage("creating summary plots")
}

# Print final summary
cat("\nLabel Transfer Summary:\n")
cat("======================\n")
print(transfer_summary)

cat("\nLabel transfer analysis complete!\n")
cat("Results saved in: 106_transfer_labels_lanner/\n")
cat("Updated objects saved as: 106_seurat_with_transferred_labels_[condition]_[method].RDS\n")

cat("\nConditions processed:\n")
for (i in 1:nrow(transfer_summary)) {
  cat("  -", transfer_summary$condition_name[i], "(", transfer_summary$method[i], "):", 
      transfer_summary$total_cells[i], "cells,", 
      transfer_summary$predicted_cell_types[i], "cell types predicted\n")
}
