# Sample by Sample Analysis Script
# Based on 04_sample_by_sample_analysis.Rmd
# Date: 2025-04-19

# Load required libraries
library(dplyr)
library(Seurat)
library(patchwork)
library(ggplot2)
library(sumoscrnaseq)


# Set working directory to project root (adjust path as needed)
# setwd("/path/to/your/project")

# Define data paths (replace with your actual paths)
h5_dir <- "data/ScRNAseq/individual_raw_counts/"
meta_path <- "data/ScRNAseq/aggregated/aggregation.csv"

# Get list of h5 files
h5_files <- list.files(h5_dir, pattern = "\\.h5$", full.names = TRUE)
print(paste("Found", length(h5_files), "h5 files"))

# Read metadata
metadata <- readr::read_csv(meta_path)
print("Metadata loaded successfully")

# Clean up metadata
metadata$molecule_h5 <- NULL
metadata$sample_name <- paste(metadata$library, metadata$batch, sep = "_")

# Read count files and create Seurat objects
seurat_list <- list()

for(file in h5_files) {
  sample_name <- gsub(".h5$", "", basename(file))
  cat("Processing sample:", sample_name, "\n")
  
  counts <- Read10X_h5(file)
  seurat_obj <- CreateSeuratObject(counts = counts, project = sample_name)
  seurat_list[[sample_name]] <- seurat_obj
}

# Add metadata to each Seurat object
for (sample_name in names(seurat_list)) {
  # Get corresponding metadata for this sample
  sample_metadata <- metadata %>% filter(sample_name == sample_name)
  
  # Add sample-level metadata to Seurat object
  for (col in colnames(sample_metadata)) {
    if (col != "sample") {
      seurat_list[[sample_name]][[col]] <- sample_metadata[[col]][1]
    }
  }
}

# Calculate mitochondrial percentage for each sample
for (sample_name in names(seurat_list)) {
  seurat_list[[sample_name]][["percent.mt"]] <- PercentageFeatureSet(seurat_list[[sample_name]], pattern = "^MT-")
}


# Print cell counts before filtering
cat("Cell counts before filtering:\n")
for (sample_name in names(seurat_list)) {
  cat(sample_name, ":", ncol(seurat_list[[sample_name]]), "cells\n")
}

# Apply quality filters
cat("Applying quality filters...\n")
percent_mt_threshold <- 40
min_nFeature_threshold <- 200
max_nFeature_threshold <- 10000
min_nCount_threshold <- 400
max_nCount_threshold <- 40000

for (sample_name in names(seurat_list)) {
  seurat_list[[sample_name]] <- subset(seurat_list[[sample_name]], 
                                      subset = nFeature_RNA > min_nFeature_threshold & nFeature_RNA < max_nFeature_threshold & percent.mt < percent_mt_threshold & nCount_RNA > min_nCount_threshold & nCount_RNA < max_nCount_threshold)
}

# Print cell counts after filtering
cat("Cell counts after filtering:\n")
for (sample_name in names(seurat_list)) {
  cat(sample_name, ":", ncol(seurat_list[[sample_name]]), "cells\n")
}

# Generate feature scatter plots for quality control for all samples
cat("Generating feature scatter plots for all samples...\n")
for (sample_name in names(seurat_list)) {
  png(filename = paste0("output/qc_scatter_", sample_name, ".png"), width = 1200, height = 600)
  
  plot1 <- FeatureScatter(seurat_list[[sample_name]], feature1 = "nCount_RNA", feature2 = "percent.mt") + 
           NoLegend() + ggtitle("RNA Count vs MT %")
  plot2 <- FeatureScatter(seurat_list[[sample_name]], feature1 = "nCount_RNA", feature2 = "nFeature_RNA") + 
           NoLegend() + ggtitle("RNA Count vs Features")
  
  print(plot1 + plot2)
  dev.off()
}

# Generate distribution plots for all samples
cat("Generating distribution plots for all samples...\n")
for (sample_name in names(seurat_list)) {
  # Convert to data frame for ggplot
  rna_counts <- data.frame(nCount_RNA = seurat_list[[sample_name]]$nCount_RNA)
  
  # Histogram
  png(filename = paste0("output/distribution_hist_", sample_name, ".png"), width = 800, height = 600)
  print(ggplot(rna_counts, aes(x = nCount_RNA)) +
        geom_histogram(bins = 100, fill = "steelblue", color = "black") +
        theme_minimal() +
        labs(title = paste("Distribution of RNA counts per cell -", sample_name),
             x = "RNA counts",
             y = "Number of cells"))
  dev.off()
  
  # Density plot
  png(filename = paste0("output/distribution_density_", sample_name, ".png"), width = 800, height = 600)
  print(ggplot(rna_counts, aes(x = nCount_RNA)) +
        geom_density(fill = "steelblue", alpha = 0.5) +
        theme_minimal() +
        labs(title = paste("Distribution of RNA counts per cell -", sample_name),
             x = "RNA counts",
             y = "Density"))
  dev.off()
}

cat("Analysis complete! Check the output/ directory for generated plots.\n")

# Save processed Seurat objects
saveRDS(seurat_list, "output/processed_seurat_list.rds")
cat("Processed Seurat objects saved to output/processed_seurat_list.rds\n") 