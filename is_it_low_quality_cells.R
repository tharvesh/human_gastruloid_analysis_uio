#!/usr/bin/env Rscript

# Script to probe specific clusters for low-quality cells
# Usage: Rscript is_it_low_quality_cells.R [sample_name] [cluster_id] [input_folder] [output_folder]
# If no arguments provided, uses default values

# Load required libraries
library(Seurat)
library(ggplot2)
library(patchwork)

# Function to analyze cluster quality
analyze_cluster_quality <- function(seurat_obj, cluster_id, sample_name, output_dir) {
  cat("Analyzing cluster", cluster_id, "quality for sample", sample_name, "\n")
  
  # Create sample-specific output directory
  sample_output_dir <- file.path(output_dir, sample_name)
  if (!dir.exists(sample_output_dir)) {
    dir.create(sample_output_dir, recursive = TRUE)
  }
  
  # Subset cells in the cluster
  cluster_cells <- WhichCells(seurat_obj, idents = cluster_id)
  cluster_obj <- subset(seurat_obj, cells = cluster_cells)
  
  cat("Number of cells in cluster", cluster_id, ":", length(cluster_cells), "\n")
  
  # --------------------------
  # 1. Quality Control Genes Violin Plot
  # --------------------------
  
  cat("Generating quality control gene violin plots...\n")
  
  # Define quality control genes
  qc_genes <- c("RPS3", "RPL13", "MT-CO1", "FOS", "JUN")
  
  # Check which genes are present in the dataset
  available_qc_genes <- qc_genes[qc_genes %in% rownames(seurat_obj)]
  
  if (length(available_qc_genes) > 0) {
    # Create violin plot for QC genes
    vln_plot <- VlnPlot(seurat_obj, features = available_qc_genes, group.by = "seurat_clusters") +
      ggtitle(paste("Quality Control Genes - Cluster", cluster_id, "Highlighted"))
    
    # Save violin plot
    vln_plot_file <- file.path(sample_output_dir, paste0("cluster_", cluster_id, "_qc_genes_violin.png"))
    ggsave(vln_plot_file, vln_plot, width = 15, height = 10, dpi = 300)
    cat("Saved QC genes violin plot:", vln_plot_file, "\n")
  } else {
    cat("Warning: No QC genes found in the dataset\n")
  }
  
  # --------------------------
  # 2. Gene Set Scoring
  # --------------------------
  
  cat("Calculating gene set scores...\n")
  
  # Define gene sets
  pluripotent <- c("POU5F1", "NANOG", "SOX2")
  mesoderm <- c("T", "MESP1", "EOMES")
  endoderm <- c("SOX17", "GATA6", "FOXA2")
  ectoderm <- c("SOX1", "PAX6", "OTX2")
  
  # Check which genes are present in each set
  available_pluripotent <- pluripotent[pluripotent %in% rownames(seurat_obj)]
  available_mesoderm <- mesoderm[mesoderm %in% rownames(seurat_obj)]
  available_endoderm <- endoderm[endoderm %in% rownames(seurat_obj)]
  available_ectoderm <- ectoderm[ectoderm %in% rownames(seurat_obj)]
  
  # Create lists for AddModuleScore (only include sets with available genes)
  gene_sets <- list()
  set_names <- c()
  
  if (length(available_pluripotent) > 0) {
    gene_sets <- c(gene_sets, list(available_pluripotent))
    set_names <- c(set_names, "Pluri")
  }
  if (length(available_mesoderm) > 0) {
    gene_sets <- c(gene_sets, list(available_mesoderm))
    set_names <- c(set_names, "Meso")
  }
  if (length(available_endoderm) > 0) {
    gene_sets <- c(gene_sets, list(available_endoderm))
    set_names <- c(set_names, "Endo")
  }
  if (length(available_ectoderm) > 0) {
    gene_sets <- c(gene_sets, list(available_ectoderm))
    set_names <- c(set_names, "Ecto")
  }
  
  if (length(gene_sets) > 0) {
    # Add module scores
    seurat_obj <- AddModuleScore(seurat_obj, features = gene_sets, name = set_names)
    
    # Create feature plot for gene set scores
    score_features <- paste0(set_names, "1")
    feature_plot <- FeaturePlot(seurat_obj, features = score_features) +
      ggtitle(paste("Gene Set Scores - Cluster", cluster_id, "Analysis"))
    
    # Save feature plot
    feature_plot_file <- file.path(sample_output_dir, paste0("cluster_", cluster_id, "_gene_set_scores.png"))
    ggsave(feature_plot_file, feature_plot, width = 15, height = 10, dpi = 300)
    cat("Saved gene set scores feature plot:", feature_plot_file, "\n")
    
    # Create violin plot for gene set scores
    vln_score_plot <- VlnPlot(seurat_obj, features = score_features, group.by = "seurat_clusters") +
      ggtitle(paste("Gene Set Scores by Cluster - Cluster", cluster_id, "Highlighted"))
    
    # Save violin plot for scores
    vln_score_file <- file.path(sample_output_dir, paste0("cluster_", cluster_id, "_gene_set_scores_violin.png"))
    ggsave(vln_score_file, vln_score_plot, width = 15, height = 10, dpi = 300)
    cat("Saved gene set scores violin plot:", vln_score_file, "\n")
  } else {
    cat("Warning: No gene sets found in the dataset\n")
  }
  
  # --------------------------
  # 3. Cluster-Specific Analysis
  # --------------------------
  
  cat("Performing cluster-specific analysis...\n")
  
  # Subset to the specific cluster
  cluster_subset <- subset(seurat_obj, idents = cluster_id)
  
  # Run PCA on the cluster subset
  cluster_subset <- RunPCA(cluster_subset, verbose = FALSE)
  
  # Run UMAP on the cluster subset
  cluster_subset <- RunUMAP(cluster_subset, dims = 1:10, verbose = FALSE)
  
  # Create UMAP plot of the cluster
  cluster_umap <- DimPlot(cluster_subset, reduction = "umap") +
    ggtitle(paste("Cluster", cluster_id, "UMAP -", sample_name))
  
  # Save cluster UMAP
  cluster_umap_file <- file.path(sample_output_dir, paste0("cluster_", cluster_id, "_umap.png"))
  ggsave(cluster_umap_file, cluster_umap, width = 10, height = 8, dpi = 300)
  cat("Saved cluster UMAP:", cluster_umap_file, "\n")
  
  # --------------------------
  # 4. Quality Assessment Summary
  # --------------------------
  
  cat("Generating quality assessment summary...\n")
  
  # Calculate quality metrics for the cluster
  cluster_meta <- cluster_subset@meta.data
  
  quality_summary <- data.frame(
    Metric = c("Number of cells", "Mean nCount_RNA", "Median nCount_RNA", 
               "Mean nFeature_RNA", "Median nFeature_RNA", "Mean percent.mt", "Median percent.mt"),
    Value = c(nrow(cluster_meta),
              mean(cluster_meta$nCount_RNA, na.rm = TRUE),
              median(cluster_meta$nCount_RNA, na.rm = TRUE),
              mean(cluster_meta$nFeature_RNA, na.rm = TRUE),
              median(cluster_meta$nFeature_RNA, na.rm = TRUE),
              mean(cluster_meta$percent.mt, na.rm = TRUE),
              median(cluster_meta$percent.mt, na.rm = TRUE))
  )
  
  # Save quality summary
  quality_summary_file <- file.path(sample_output_dir, paste0("cluster_", cluster_id, "_quality_summary.csv"))
  write.csv(quality_summary, file = quality_summary_file, row.names = FALSE)
  cat("Saved quality summary:", quality_summary_file, "\n")
  
  # Print quality summary
  cat("\nQuality Assessment Summary for Cluster", cluster_id, ":\n")
  cat(paste(rep("=", 50), collapse = ""), "\n")
  print(quality_summary)
  
  cat("\nCluster quality analysis complete for cluster", cluster_id, "\n")
  return(TRUE)
}

# Main function
main <- function() {
  # Get command line arguments
  args <- commandArgs(trailingOnly = TRUE)
  
  # Set default values if no arguments provided
  if (length(args) == 0) {
    sample_name <- "1-2-1a_2-2-1"
    cluster_id <- NULL  # No default cluster - user must specify
    input_folder <- "output/processed_samples"
    output_folder <- "output/cluster_quality_analysis"
    cat("No arguments provided. Using default sample and folders:\n")
    cat("Sample:", sample_name, "\n")
    cat("Input folder:", input_folder, "\n")
    cat("Output folder:", output_folder, "\n")
    cat("Note: Cluster ID must be specified. Use -h or --help for usage.\n\n")
  } else if (length(args) == 1) {
    if (args[1] %in% c("-h", "--help", "help")) {
      cat("Usage: Rscript is_it_low_quality_cells.R [sample_name] [cluster_id] [input_folder] [output_folder]\n")
      cat("\nArguments:\n")
      cat("  sample_name    Name of the sample to analyze (default: 1-2-1a_2-2-1)\n")
      cat("  cluster_id     ID of the cluster to analyze (required)\n")
      cat("  input_folder   Folder containing processed RDS files (default: output/processed_samples)\n")
      cat("  output_folder  Output folder for results (default: output/cluster_quality_analysis)\n")
      cat("\nExamples:\n")
      cat("  Rscript is_it_low_quality_cells.R 1-2-1a_2-2-1 0\n")
      cat("  Rscript is_it_low_quality_cells.R 1-2-1a_2-2-1 5 output/processed_samples output/cluster_quality_analysis\n")
      cat("  Rscript is_it_low_quality_cells.R --help\n")
      quit(status = 0)
    }
    sample_name <- args[1]
    cluster_id <- NULL  # No default cluster - user must specify
    input_folder <- "output/processed_samples"
    output_folder <- "output/cluster_quality_analysis"
    cat("Using provided sample name and default folders:\n")
    cat("Sample:", sample_name, "\n")
    cat("Input folder:", input_folder, "\n")
    cat("Output folder:", output_folder, "\n")
    cat("Note: Cluster ID must be specified. Use -h or --help for usage.\n\n")
  } else if (length(args) == 2) {
    sample_name <- args[1]
    cluster_id <- args[2]
    input_folder <- "output/processed_samples"
    output_folder <- "output/cluster_quality_analysis"
    cat("Using provided sample name and cluster ID:\n")
    cat("Sample:", sample_name, "\n")
    cat("Cluster ID:", cluster_id, "\n")
    cat("Input folder:", input_folder, "\n")
    cat("Output folder:", output_folder, "\n\n")
  } else if (length(args) >= 3) {
    sample_name <- args[1]
    cluster_id <- args[2]
    input_folder <- args[3]
    output_folder <- if (length(args) >= 4) args[4] else "output/cluster_quality_analysis"
    cat("Using provided arguments:\n")
    cat("Sample:", sample_name, "\n")
    cat("Cluster ID:", cluster_id, "\n")
    cat("Input folder:", input_folder, "\n")
    cat("Output folder:", output_folder, "\n\n")
  }
  
  # Check if input folder exists
  if (!dir.exists(input_folder)) {
    cat("Error: Input folder", input_folder, "does not exist.\n")
    cat("Please provide a valid input folder path.\n")
    cat("Usage: Rscript is_it_low_quality_cells.R [sample_name] [cluster_id] [input_folder] [output_folder]\n")
    cat("Example: Rscript is_it_low_quality_cells.R 1-2-1a_2-2-1 0 output/processed_samples output/cluster_quality_analysis\n")
    quit(status = 1)
  }
  
  # Look for the specific sample file
  sample_file <- file.path(input_folder, paste0("processed_", sample_name, ".rds"))
  
  if (!file.exists(sample_file)) {
    cat("Error: Sample file", sample_file, "does not exist.\n")
    cat("Available files in", input_folder, ":\n")
    available_files <- list.files(input_folder, pattern = "\\.rds$", full.names = FALSE)
    for (file in available_files) {
      cat("  -", file, "\n")
    }
    quit(status = 1)
  }
  
  # Create output folder
  if (!dir.exists(output_folder)) {
    dir.create(output_folder, recursive = TRUE)
    cat("Created output folder:", output_folder, "\n")
  }
  
  # Load the Seurat object
  cat("Loading Seurat object:", sample_file, "\n")
  seurat_obj <- readRDS(sample_file)
  
  # Check if it's a Seurat object
  if (!inherits(seurat_obj, "Seurat")) {
    cat("Error: File does not contain a Seurat object.\n")
    quit(status = 1)
  }
  
  # Get available clusters
  available_clusters <- sort(as.character(unique(Idents(seurat_obj))))
  cat("Available clusters in", sample_name, ":", paste(available_clusters, collapse = ", "), "\n")
  
  # Check if cluster_id is provided
  if (is.null(cluster_id)) {
    cat("\nError: Cluster ID must be specified.\n")
    cat("Available clusters:", paste(available_clusters, collapse = ", "), "\n")
    cat("Usage: Rscript is_it_low_quality_cells.R [sample_name] [cluster_id] [input_folder] [output_folder]\n")
    cat("Example: Rscript is_it_low_quality_cells.R", sample_name, "0\n")
    quit(status = 1)
  }
  
  # Check if the cluster exists
  if (!cluster_id %in% available_clusters) {
    cat("Error: Cluster", cluster_id, "does not exist in the Seurat object.\n")
    cat("Available clusters:", paste(available_clusters, collapse = ", "), "\n")
    quit(status = 1)
  }
  
  # Analyze the cluster quality
  success <- analyze_cluster_quality(seurat_obj, cluster_id, sample_name, output_folder)
  
  if (success) {
    cat("\n")
    cat(paste(rep("=", 50), collapse = ""), "\n")
    cat("CLUSTER QUALITY ANALYSIS COMPLETE\n")
    cat(paste(rep("=", 50), collapse = ""), "\n")
    cat("Sample:", sample_name, "\n")
    cat("Cluster ID:", cluster_id, "\n")
    cat("Output folder:", file.path(output_folder, sample_name), "\n")
    cat("\nGenerated files:\n")
    output_files <- list.files(file.path(output_folder, sample_name), full.names = FALSE)
    for (file in output_files) {
      cat("  -", file, "\n")
    }
  } else {
    cat("Error: Cluster quality analysis failed.\n")
    quit(status = 1)
  }
}

# Run the main function
main() 