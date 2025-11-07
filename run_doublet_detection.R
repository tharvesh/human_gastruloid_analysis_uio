#!/usr/bin/env Rscript

# Run doublet detection using run_scdblfinder function from sumoscrnaseq package
# Usage: Rscript run_doublet_detection.R [input_directory] [output_directory]
# Example: Rscript run_doublet_detection.R output/processed_samples output/doublet_results
# Example: Rscript run_doublet_detection.R output/filtered_samples output/doublet_filtered_results

library(sumoscrnaseq)
library(Seurat)
library(ggplot2)
library(patchwork)
library(knitr)
library(kableExtra)

# Get command line arguments
args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 2) {
  stop("Usage: Rscript run_doublet_detection.R [input_directory] [output_directory]\n",
       "Example: Rscript run_doublet_detection.R output/processed_samples output/doublet_results\n",
       "Example: Rscript run_doublet_detection.R output/filtered_samples output/doublet_filtered_results")
}

input_dir <- args[1]
output_dir <- args[2]

# Check if input directory exists
if (!dir.exists(input_dir)) {
  stop("Input directory not found: ", input_dir)
}

# Get list of RDS files in input directory
rds_files <- list.files(input_dir, pattern = "\\.rds$", full.names = TRUE)
if (length(rds_files) == 0) {
  stop("No RDS files found in: ", input_dir)
}

# Extract sample names from filenames
sample_names <- gsub("\\.rds$", "", basename(rds_files))

cat("Processing", length(sample_names), "sample(s) from:", input_dir, "\n")
cat("Sample files:", paste(sample_names, collapse = ", "), "\n")

# Create output directories
doublet_dir <- file.path(output_dir, "doublet_detection")
if (!dir.exists(doublet_dir)) dir.create(doublet_dir, recursive = TRUE)

umap_dir <- file.path(output_dir, "doublet_umap_plots")
if (!dir.exists(umap_dir)) dir.create(umap_dir, recursive = TRUE)

metadata_dir <- file.path(output_dir, "doublet_metadata")
if (!dir.exists(metadata_dir)) dir.create(metadata_dir, recursive = TRUE)

# Initialize summary data
summary_data <- data.frame(
  sample_name = character(),
  total_cells = integer(),
  singlets = integer(),
  doublets = integer(),
  doublet_percentage = numeric(),
  mean_doublet_score = numeric(),
  median_doublet_score = numeric(),
  stringsAsFactors = FALSE
)

# Process each sample
for (i in seq_along(sample_names)) {
  sample_name <- sample_names[i]
  rds_file <- rds_files[i]
  
  cat("Processing sample:", sample_name, "\n")
  cat("  Input file:", rds_file, "\n")
  
  # Load Seurat object
  seurat_obj <- readRDS(rds_file)
  
  # Run doublet detection
  cat("  Running doublet detection...\n")
  tryCatch({
    seurat_obj <- sumoscrnaseq::run_scdblfinder(seurat_obj)
    
    # Check if doublet information was added
    if (!"scDblFinder_class" %in% colnames(seurat_obj@meta.data)) {
      cat("    Warning: scDblFinder results not found in metadata for", sample_name, "\n")
      next
    }
    
    # Get doublet statistics
    doublet_stats <- table(seurat_obj$scDblFinder_class)
    total_cells <- ncol(seurat_obj)
    doublet_percentage <- round((doublet_stats["doublet"] / total_cells) * 100, 2)
    mean_score <- round(mean(seurat_obj$scDblFinder_score, na.rm = TRUE), 3)
    median_score <- round(median(seurat_obj$scDblFinder_score, na.rm = TRUE), 3)
    
    cat("    Doublet detection results:\n")
    cat("      Total cells:", total_cells, "\n")
    cat("      Singlets:", doublet_stats["singlet"], "\n")
    cat("      Doublets:", doublet_stats["doublet"], "\n")
    cat("      Doublet percentage:", doublet_percentage, "%\n")
    cat("      Mean doublet score:", mean_score, "\n")
    cat("      Median doublet score:", median_score, "\n")
    
    # Add to summary data
    summary_data <- rbind(summary_data, data.frame(
      sample_name = sample_name,
      total_cells = total_cells,
      singlets = doublet_stats["singlet"],
      doublets = doublet_stats["doublet"],
      doublet_percentage = doublet_percentage,
      mean_doublet_score = mean_score,
      median_doublet_score = median_score,
      stringsAsFactors = FALSE
    ))
    
    # Save metadata
    cat("    Saving metadata...\n")
    metadata_file <- file.path(metadata_dir, paste0("metadata_doublets_", sample_name, ".csv"))
    write.csv(seurat_obj@meta.data, metadata_file, row.names = TRUE)
    cat("      Metadata saved:", metadata_file, "\n")
    
    # Create UMAP plots
    if ("umap" %in% names(seurat_obj@reductions)) {
      cat("    Creating UMAP plots...\n")
      
      # Create sample-specific UMAP directory
      sample_umap_dir <- file.path(umap_dir, sample_name)
      if (!dir.exists(sample_umap_dir)) dir.create(sample_umap_dir)
      
      # UMAP plot colored by doublet classification
      p1 <- DimPlot(seurat_obj, reduction = "umap", group.by = "scDblFinder_class", 
                   label = TRUE, repel = TRUE) +
        ggtitle(paste("Doublet Detection -", sample_name)) +
        theme(plot.title = element_text(hjust = 0.5))
      
      # UMAP plot colored by doublet score
      p2 <- FeaturePlot(seurat_obj, features = "scDblFinder_score", reduction = "umap") +
        ggtitle(paste("Doublet Score -", sample_name)) +
        theme(plot.title = element_text(hjust = 0.5))
      
      # Combine plots
      combined_plot <- p1 + p2
      combined_file <- file.path(sample_umap_dir, paste0("umap_doublet_", sample_name, ".png"))
      ggsave(combined_file, combined_plot, width = 16, height = 8, dpi = 300)
      cat("      Combined UMAP plot saved:", combined_file, "\n")
      
      # Create additional UMAP plots with other features
      features_to_plot <- c("nCount_RNA", "nFeature_RNA", "seurat_clusters")
      
      for (feature in features_to_plot) {
        if (feature %in% colnames(seurat_obj@meta.data)) {
          plot_file <- file.path(sample_umap_dir, paste0("umap_", sample_name, "_", feature, "_with_doublets.png"))
          
          if (feature == "seurat_clusters") {
            p <- DimPlot(seurat_obj, reduction = "umap", group.by = feature, label = TRUE) +
              ggtitle(paste("UMAP -", feature, "with Doublet Detection")) +
              theme(plot.title = element_text(hjust = 0.5))
          } else {
            p <- FeaturePlot(seurat_obj, features = feature, reduction = "umap") +
              ggtitle(paste("UMAP -", feature, "with Doublet Detection")) +
              theme(plot.title = element_text(hjust = 0.5))
          }
          
          ggsave(plot_file, p, width = 8, height = 6, dpi = 300)
          cat("      UMAP plot saved:", plot_file, "\n")
        }
      }
    } else {
      cat("    Warning: UMAP not found for", sample_name, "- skipping UMAP plots\n")
    }
    
    # Save processed object with doublet information
    processed_file <- file.path(doublet_dir, paste0("processed_with_doublets_", sample_name, ".rds"))
    saveRDS(seurat_obj, processed_file)
    cat("      Processed object saved:", processed_file, "\n")
    
  }, error = function(e) {
    cat("    Error processing", sample_name, ":", e$message, "\n")
  })
  
  # Clear from memory
  rm(seurat_obj)
  gc()
  
  cat("  Completed sample:", sample_name, "\n\n")
}

# Create HTML summary report
cat("Creating HTML summary report...\n")

html_content <- paste0('
<!DOCTYPE html>
<html>
<head>
    <title>Doublet Detection Summary Report</title>
    <style>
        body { font-family: Arial, sans-serif; margin: 40px; }
        h1 { color: #2c3e50; border-bottom: 3px solid #3498db; padding-bottom: 10px; }
        h2 { color: #34495e; margin-top: 30px; }
        h3 { color: #7f8c8d; }
        .summary-table { border-collapse: collapse; width: 100%; margin: 20px 0; }
        .summary-table th, .summary-table td { border: 1px solid #ddd; padding: 12px; text-align: left; }
        .summary-table th { background-color: #3498db; color: white; }
        .summary-table tr:nth-child(even) { background-color: #f2f2f2; }
        .summary-table tr:hover { background-color: #ddd; }
        .highlight { background-color: #fff3cd; padding: 15px; border-left: 4px solid #ffc107; margin: 20px 0; }
        .info-box { background-color: #d1ecf1; padding: 15px; border-left: 4px solid #17a2b8; margin: 20px 0; }
        .warning-box { background-color: #f8d7da; padding: 15px; border-left: 4px solid #dc3545; margin: 20px 0; }
        .success-box { background-color: #d4edda; padding: 15px; border-left: 4px solid #28a745; margin: 20px 0; }
    </style>
</head>
<body>
    <h1>Doublet Detection Summary Report</h1>
    <p><strong>Generated:</strong> ', Sys.time(), '</p>
    <p><strong>Input directory:</strong> ', input_dir, '</p>
    <p><strong>Output directory:</strong> ', output_dir, '</p>
    <p><strong>Samples processed:</strong> ', length(sample_names), '</p>
    
    <div class="info-box">
        <h3>Analysis Overview</h3>
        <p>This report summarizes doublet detection results using the <code>run_scdblfinder</code> function from the sumoscrnaseq package. 
        Doublet detection was performed on the specified input directory containing Seurat RDS files.</p>
    </div>
    
    <h2>Summary Statistics</h2>
    <table class="summary-table">
        <tr>
            <th>Sample</th>
            <th>Total Cells</th>
            <th>Singlets</th>
            <th>Doublets</th>
            <th>Doublet %</th>
            <th>Mean Score</th>
            <th>Median Score</th>
        </tr>')

# Add table rows
for (i in 1:nrow(summary_data)) {
  row <- summary_data[i, ]
  html_content <- paste0(html_content, '
        <tr>
            <td>', row$sample_name, '</td>
            <td>', row$total_cells, '</td>
            <td>', row$singlets, '</td>
            <td>', row$doublets, '</td>
            <td>', row$doublet_percentage, '%</td>
            <td>', row$mean_doublet_score, '</td>
            <td>', row$median_doublet_score, '</td>
        </tr>')
}

html_content <- paste0(html_content, '
    </table>
    
    <h2>Key Findings</h2>')

# Calculate overall statistics
if (nrow(summary_data) > 0) {
  # Find samples with highest doublet percentages
  high_doublet <- summary_data[order(summary_data$doublet_percentage, decreasing = TRUE), ]
  top_3_high <- head(high_doublet, 3)
  
  # Find samples with lowest doublet percentages
  low_doublet <- summary_data[order(summary_data$doublet_percentage), ]
  top_3_low <- head(low_doublet, 3)
  
  # Calculate average doublet percentage
  avg_doublet <- round(mean(summary_data$doublet_percentage), 2)
  
  html_content <- paste0(html_content, '
    <div class="highlight">
        <h3>Overall Statistics</h3>
        <p><strong>Average doublet percentage across all datasets:</strong> ', avg_doublet, '%</p>
        <p><strong>Total datasets analyzed:</strong> ', nrow(summary_data), '</p>
    </div>
    
    <div class="warning-box">
        <h3>Samples with Highest Doublet Rates</h3>')
  
  for (i in 1:nrow(top_3_high)) {
    html_content <- paste0(html_content, '
        <p><strong>', top_3_high$sample_name[i], '</strong>: ', 
        top_3_high$doublet_percentage[i], '% doublets (', top_3_high$doublets[i], ' out of ', top_3_high$total_cells[i], ' cells)</p>')
  }
  
  html_content <- paste0(html_content, '
    </div>
    
    <div class="success-box">
        <h3>Samples with Lowest Doublet Rates</h3>')
  
  for (i in 1:nrow(top_3_low)) {
    html_content <- paste0(html_content, '
        <p><strong>', top_3_low$sample_name[i], '</strong>: ', 
        top_3_low$doublet_percentage[i], '% doublets (', top_3_low$doublets[i], ' out of ', top_3_low$total_cells[i], ' cells)</p>')
  }
  
  html_content <- paste0(html_content, '
    </div>')
}

html_content <- paste0(html_content, '
    
    <h2>Output Files</h2>
    <div class="info-box">
        <h3>Generated Files</h3>
        <p><strong>Processed objects:</strong> <code>', doublet_dir, '</code></p>
        <p><strong>Metadata files:</strong> <code>', metadata_dir, '</code></p>
        <p><strong>UMAP plots:</strong> <code>', umap_dir, '</code></p>
        <p><strong>Summary report:</strong> This HTML file</p>
    </div>
    
    <h2>Methodology</h2>
    <div class="info-box">
        <h3>Doublet Detection Method</h3>
        <p>The analysis used the <code>run_scdblfinder</code> function from the sumoscrnaseq package, which:</p>
        <ul>
            <li>Converts Seurat objects to SingleCellExperiment format</li>
            <li>Applies scDblFinder algorithm for doublet detection</li>
            <li>Adds doublet classification (singlet/doublet) to metadata</li>
            <li>Calculates doublet scores for each cell</li>
        </ul>
    </div>
    
    <h2>Interpretation</h2>
    <div class="info-box">
        <h3>Understanding the Results</h3>
        <p><strong>Doublet Classification:</strong> Cells are classified as either "singlet" (single cell) or "doublet" (multiple cells)</p>
        <p><strong>Doublet Score:</strong> Continuous score indicating confidence in doublet classification (higher scores = more likely to be doublets)</p>
        <p><strong>Expected Doublet Rates:</strong> Typically 5-10% for well-prepared single-cell experiments</p>
    </div>
    
    <div class="highlight">
        <h3>Next Steps</h3>
        <p>Based on these results, consider:</p>
        <ul>
            <li>Removing doublets from downstream analysis</li>
            <li>Investigating samples with unusually high doublet rates</li>
            <li>Using doublet scores for quality control thresholds</li>
            <li>Comparing results across different datasets or processing steps</li>
        </ul>
    </div>
    
    <hr>
    <p><em>Report generated by doublet detection pipeline using sumoscrnaseq package</em></p>
</body>
</html>')

# Save HTML report
html_file <- file.path(doublet_dir, "doublet_detection_summary.html")
writeLines(html_content, html_file)
cat("HTML summary report saved:", html_file, "\n")

# Save summary data as CSV
csv_file <- file.path(doublet_dir, "doublet_detection_summary.csv")
write.csv(summary_data, csv_file, row.names = FALSE)
cat("Summary CSV saved:", csv_file, "\n")

# Print summary to console
cat("\nDoublet Detection Summary:\n")
cat("==========================\n")
if (nrow(summary_data) > 0) {
  print(summary_data)
} else {
  cat("No data processed successfully.\n")
}

cat("\nDoublet detection analysis complete!\n")
cat("Results saved in:", output_dir, "\n")
cat("HTML report:", html_file, "\n") 