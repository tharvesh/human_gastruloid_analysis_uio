#!/usr/bin/env Rscript

# Script to merge all Seurat objects from RDS files in subdirectories
# and convert the merged object to Loupe format
# Usage: Rscript merge_and_convert_to_loupe.R

# Load required libraries
library(loupeR)
library(Seurat)

# Define the base directory (where the script is located)
# This should be the 301_transfer_labels_2d_samples directory
script_path <- commandArgs(trailingOnly = FALSE)
file_arg <- "--file="
match <- grep(file_arg, script_path)
if (length(match) > 0) {
  base_dir <- dirname(normalizePath(sub(file_arg, "", script_path[match])))
} else {
  # If run interactively or without --file, assume we're in the right directory
  base_dir <- getwd()
}

cat("Base directory:", base_dir, "\n\n")

# Define sample subdirectories
sample_dirs <- c("CHIR", "RACL", "TNKSi", "UT")

# Function to find RDS file in a directory
find_rds_file <- function(dir_path) {
  rds_files <- list.files(dir_path, pattern = "\\.rds$", full.names = TRUE, ignore.case = TRUE)
  if (length(rds_files) > 0) {
    return(rds_files[1])  # Return first RDS file found
  }
  return(NULL)
}

# Load all Seurat objects
cat("Loading Seurat objects from subdirectories...\n")
seurat_list <- list()

for (sample_dir in sample_dirs) {
  dir_path <- file.path(base_dir, sample_dir)
  
  if (!dir.exists(dir_path)) {
    cat("Warning: Directory", dir_path, "does not exist. Skipping.\n")
    next
  }
  
  rds_file <- find_rds_file(dir_path)
  
  if (is.null(rds_file)) {
    cat("Warning: No RDS file found in", dir_path, ". Skipping.\n")
    next
  }
  
  cat("  Loading:", basename(rds_file), "\n")
  
  tryCatch({
    seurat_obj <- readRDS(rds_file)
    
    # Check if it's a Seurat object
    if (!inherits(seurat_obj, "Seurat")) {
      cat("    Warning: File does not contain a Seurat object. Skipping.\n")
      next
    }
    
    # Add sample identifier to metadata
    seurat_obj$sample_id <- sample_dir
    seurat_obj$original_sample <- sample_dir
    
    seurat_list[[sample_dir]] <- seurat_obj
    cat("    Successfully loaded:", ncol(seurat_obj), "cells\n")
    
  }, error = function(e) {
    cat("    Error loading", rds_file, ":", e$message, "\n")
  })
}

if (length(seurat_list) == 0) {
  cat("\nError: No Seurat objects were successfully loaded.\n")
  quit(status = 1)
}

cat("\nLoaded", length(seurat_list), "Seurat objects\n")
cat("Samples:", paste(names(seurat_list), collapse = ", "), "\n\n")

# Merge all Seurat objects
cat("Merging Seurat objects...\n")
if (length(seurat_list) == 1) {
  merged_seurat <- seurat_list[[1]]
  cat("  Only one object, no merge needed.\n")
} else {
  cat("  Merging", length(seurat_list), "objects...\n")
  merged_seurat <- merge(
    seurat_list[[1]], 
    y = seurat_list[-1], 
    add.cell.ids = names(seurat_list),
    project = "merged_2d_samples"
  )
}

cat("  Merged object contains:", ncol(merged_seurat), "cells\n")
cat("  Merged object contains:", nrow(merged_seurat), "features\n\n")

# Check if RNA assay exists
if (!"RNA" %in% names(merged_seurat@assays)) {
  cat("Error: RNA assay not found in merged object.\n")
  quit(status = 1)
}

# Set default assay to RNA
DefaultAssay(merged_seurat) <- "RNA"

# Check available reductions
cat("Checking available reductions in merged object...\n")
available_reductions <- names(merged_seurat@reductions)
cat("  Available reductions:", paste(available_reductions, collapse = ", "), "\n")

# If no reductions, compute them for the merged object
if (length(available_reductions) == 0) {
  cat("  No reductions found in merged object.\n")
  cat("  Note: Merging Seurat objects doesn't preserve reductions.\n")
  cat("  Computing PCA and UMAP for merged object...\n")
  
  # Normalize and find variable features if not already done
  if (length(VariableFeatures(merged_seurat)) == 0) {
    cat("    Normalizing data and finding variable features...\n")
    merged_seurat <- NormalizeData(merged_seurat, normalization.method = "LogNormalize", scale.factor = 10000)
    merged_seurat <- FindVariableFeatures(merged_seurat, selection.method = "vst", nfeatures = 2000)
  } else {
    cat("    Variable features already computed.\n")
  }
  
  # Scale data
  cat("    Scaling data...\n")
  merged_seurat <- ScaleData(merged_seurat, features = rownames(merged_seurat), verbose = FALSE)
  
  # Run PCA
  cat("    Running PCA...\n")
  merged_seurat <- RunPCA(merged_seurat, features = VariableFeatures(object = merged_seurat), verbose = FALSE)
  
  # Run UMAP
  cat("    Running UMAP...\n")
  merged_seurat <- RunUMAP(merged_seurat, dims = 1:30, verbose = FALSE)
  
  cat("  Reductions computed successfully.\n")
}

# Convert to Loupe format
cat("\nConverting merged Seurat object to Loupe format...\n")

tryCatch({
  # Get the RNA assay
  assay <- merged_seurat[["RNA"]]
  
  # Get counts matrix
  counts <- counts_matrix_from_assay(assay)
  
  # Get clusters
  clusters <- select_clusters(merged_seurat)
  cat("  Clusters found:", length(clusters), "\n")
  
  # Get projections - try select_projections first, then manual extraction
  projections <- select_projections(merged_seurat)
  
  # If select_projections returns empty or NULL, try manual extraction
  if (is.null(projections) || length(projections) == 0) {
    cat("  select_projections returned empty. Trying manual extraction...\n")
    projections <- list()
    
    if ("umap" %in% names(merged_seurat@reductions)) {
      projections$UMAP <- Embeddings(merged_seurat, reduction = "umap")
      cat("    Extracted UMAP projection\n")
    }
    if ("tsne" %in% names(merged_seurat@reductions)) {
      projections$tSNE <- Embeddings(merged_seurat, reduction = "tsne")
      cat("    Extracted tSNE projection\n")
    }
    if ("pca" %in% names(merged_seurat@reductions)) {
      # Use first 2 PCs as a projection
      pca_emb <- Embeddings(merged_seurat, reduction = "pca")
      if (ncol(pca_emb) >= 2) {
        projections$PCA <- pca_emb[, 1:2]
        cat("    Extracted PCA projection (first 2 components)\n")
      }
    }
  }
  
  cat("  Projections found:", length(projections), "\n")
  
  if (length(projections) == 0) {
    cat("  Warning: No projections available. Loupe conversion may fail.\n")
    cat("  Consider running PCA and UMAP on the merged object first.\n")
  }
  
  # Create output filename
  output_file <- file.path(base_dir, "merged_2d_samples.cloupe")
  
  cat("  Creating Loupe file...\n")
  create_loupe(
    counts,
    clusters = clusters,
    projections = projections
  )
  
  # Move the created file to the desired location
  if (file.exists("converted.cloupe")) {
    file.rename("converted.cloupe", output_file)
    cat("  Successfully created:", output_file, "\n")
  } else {
    cat("  Error: Loupe file was not created.\n")
    quit(status = 1)
  }
  
}, error = function(e) {
  cat("  Error converting to Loupe:", e$message, "\n")
  cat("\n  Suggestion: The merged object may need UMAP projections.\n")
  cat("  Try running PCA and UMAP on the merged object before conversion:\n")
  cat("    merged_seurat <- RunPCA(merged_seurat)\n")
  cat("    merged_seurat <- RunUMAP(merged_seurat, dims = 1:30)\n")
  quit(status = 1)
})

# Save merged Seurat object as RDS for future use
rds_output <- file.path(base_dir, "merged_2d_samples_seurat.RDS")
cat("\nSaving merged Seurat object to:", rds_output, "\n")
saveRDS(merged_seurat, file = rds_output)
cat("  Successfully saved merged Seurat object.\n")

# Summary
cat("\n", paste0(rep("=", 60), collapse = ""), "\n")
cat("MERGE AND CONVERSION SUMMARY\n")
cat(paste0(rep("=", 60), collapse = ""), "\n")
cat("Samples merged:", length(seurat_list), "\n")
cat("  -", paste(names(seurat_list), collapse = "\n  - "), "\n")
cat("\nMerged object statistics:\n")
cat("  Total cells:", ncol(merged_seurat), "\n")
cat("  Total features:", nrow(merged_seurat), "\n")
cat("\nOutput files:\n")
cat("  -", basename(output_file), "\n")
cat("  -", basename(rds_output), "\n")
cat("\nConversion complete!\n")

