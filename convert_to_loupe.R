#!/usr/bin/env Rscript

# Script to convert RDS files containing Seurat objects to Loupe files
# Usage: Rscript convert_to_loupe.R [input_folder] [output_folder]
# If no arguments provided, uses default folders

# Load required libraries
library(loupeR)
library(Seurat)

# Function to convert a single RDS file to Loupe
convert_rds_to_loupe <- function(rds_file, output_dir) {
  # Extract sample name from filename
  sample_name <- tools::file_path_sans_ext(basename(rds_file))
  
  cat("Processing:", sample_name, "\n")
  
  # Load the Seurat object
  seurat_obj <- readRDS(rds_file)
  
  # Check if it's a Seurat object
  if (!inherits(seurat_obj, "Seurat")) {
    cat("Warning: File", rds_file, "does not contain a Seurat object. Skipping.\n")
    return(FALSE)
  }
  
  # Check if RNA assay exists
  if (!"RNA" %in% names(seurat_obj@assays)) {
    cat("Warning: RNA assay not found in", sample_name, ". Skipping.\n")
    return(FALSE)
  }
  
  # Gene Expression RNA assay
  assay <- seurat_obj[["RNA"]]
  
  # Get counts matrix from either the old or newer formats of assay
  counts <- counts_matrix_from_assay(assay)
  
  # Create output filename
  output_file <- file.path(output_dir, paste0(sample_name, ".cloupe"))
  
  # Convert the count matrix, clusters, and projections into a Loupe file
  tryCatch({
    create_loupe(
      counts,
      clusters = select_clusters(seurat_obj),
      projections = select_projections(seurat_obj)
    )
    # The create_loupe function should save to the current directory
    # We need to move the file to the desired location
    if (file.exists("converted.cloupe")) {
      file.rename("converted.cloupe", output_file)
      cat("Successfully created:", output_file, "\n")
      return(TRUE)
    } else {
      cat("Error: Loupe file was not created for", sample_name, "\n")
      return(FALSE)
    }
  }, error = function(e) {
    cat("Error converting", sample_name, ":", e$message, "\n")
    return(FALSE)
  })
}

# Main function
main <- function() {
  # Get command line arguments
  args <- commandArgs(trailingOnly = TRUE)
  
  # Set default folders if no arguments provided
  if (length(args) == 0) {
    input_folder <- "output/processed_samples"
    output_folder <- "output/loupe_files"
    cat("No arguments provided. Using default folders:\n")
    cat("Input folder:", input_folder, "\n")
    cat("Output folder:", output_folder, "\n\n")
  } else if (length(args) == 1) {
    input_folder <- args[1]
    output_folder <- "output/loupe_files"
    cat("Using provided input folder and default output folder:\n")
    cat("Input folder:", input_folder, "\n")
    cat("Output folder:", output_folder, "\n\n")
  } else if (length(args) >= 2) {
    input_folder <- args[1]
    output_folder <- args[2]
    cat("Using provided folders:\n")
    cat("Input folder:", input_folder, "\n")
    cat("Output folder:", output_folder, "\n\n")
  }
  
  # Check if input folder exists
  if (!dir.exists(input_folder)) {
    cat("Error: Input folder", input_folder, "does not exist.\n")
    cat("Please provide a valid input folder path.\n")
    cat("Usage: Rscript convert_to_loupe.R [input_folder] [output_folder]\n")
    cat("Example: Rscript convert_to_loupe.R output/processed_samples output/loupe_files\n")
    quit(status = 1)
  }
  
  # Create output folder
  if (!dir.exists(output_folder)) {
    dir.create(output_folder, recursive = TRUE)
    cat("Created output folder:", output_folder, "\n")
  }
  
  # Find all RDS files in the input folder
  rds_files <- list.files(input_folder, pattern = "\\.rds$", full.names = TRUE, ignore.case = TRUE)
  
  if (length(rds_files) == 0) {
    cat("No RDS files found in", input_folder, "\n")
    cat("Please check the input folder path and ensure it contains .rds files.\n")
    quit(status = 1)
  }
  
  cat("Found", length(rds_files), "RDS files to process.\n")
  cat("Files to process:\n")
  for (file in rds_files) {
    cat("  -", basename(file), "\n")
  }
  cat("\n")
  
  # Process each RDS file
  successful_conversions <- 0
  failed_conversions <- 0
  
  for (rds_file in rds_files) {
    if (convert_rds_to_loupe(rds_file, output_folder)) {
      successful_conversions <- successful_conversions + 1
    } else {
      failed_conversions <- failed_conversions + 1
    }
  }
  
  # Summary
  cat("\n", paste0(rep("=", 50), collapse = ""), "\n")
  cat("CONVERSION SUMMARY\n")
  cat(paste0(rep("=", 50), collapse = ""), "\n")
  cat("Total files processed:", length(rds_files), "\n")
  cat("Successful conversions:", successful_conversions, "\n")
  cat("Failed conversions:", failed_conversions, "\n")
  cat("Output folder:", output_folder, "\n")
  
  if (successful_conversions > 0) {
    cat("\nSuccessfully created Loupe files:\n")
    created_files <- list.files(output_folder, pattern = "\\.cloupe$", full.names = FALSE)
    for (file in created_files) {
      cat("  -", file, "\n")
    }
  }
  
  cat("\nConversion complete!\n")
}

# Run the main function
main() 