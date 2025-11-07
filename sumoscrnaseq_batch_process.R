# Batch processing of Seurat objects using sumoscrnaseq
# Memory-efficient version: process and save samples individually
library(sumoscrnaseq)
library(Seurat)

# Load the processed Seurat list
seurat_list <- readRDS("output/processed_seurat_list.rds")

# Directory to save QC plot PDFs
qc_plot_dir <- "output/sumoscrnaseq_qc_plots"
if (!dir.exists(qc_plot_dir)) dir.create(qc_plot_dir)

# Directory to save individual processed samples
processed_dir <- "output/processed_samples"
if (!dir.exists(processed_dir)) dir.create(processed_dir)

# Process each Seurat object individually to save memory
for (sample_name in names(seurat_list)) {
  cat("Processing sample:", sample_name, "\n")
  
  # Get the sample and remove from main list to free memory
  seurat_obj <- seurat_list[[sample_name]]
  seurat_list[[sample_name]] <- NULL  # Remove from main list
  
  # Run process_seurat
  cat("  Running process_seurat...\n")
  seurat_obj <- sumoscrnaseq::process_seurat(seurat_obj)

  # Run create_qc_plots and save all plots to a PDF
  cat("  Creating QC plots...\n")
  plot_file <- file.path(qc_plot_dir, paste0("qc_", sample_name, ".pdf"))
  sumoscrnaseq::create_qc_plots(seurat_obj, output_file = plot_file)
  cat("  QC plots saved to:", plot_file, "\n")

  # Save individual processed sample
  sample_file <- file.path(processed_dir, paste0("processed_", sample_name, ".rds"))
  saveRDS(seurat_obj, sample_file)
  cat("  Processed sample saved to:", sample_file, "\n")
  
  # Clear from memory
  rm(seurat_obj)
  gc()
  
  cat("  Completed sample:", sample_name, "\n\n")
}

cat("All samples processed!\n")
cat("Individual processed samples saved in:", processed_dir, "\n")
cat("QC plots saved in:", qc_plot_dir, "\n")

# Optional: Create a combined list if needed (but this will use more memory)
cat("\nTo create a combined list later, run:\n")
cat("processed_files <- list.files('", processed_dir, "', pattern='.rds', full.names=TRUE)\n")
cat("combined_list <- lapply(processed_files, readRDS)\n")
cat("names(combined_list) <- gsub('processed_|.rds', '', basename(processed_files))\n")
cat("saveRDS(combined_list, 'output/processed_seurat_list_sumoscrnaseq.rds')\n") 