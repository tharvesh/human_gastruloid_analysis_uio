# =============================================================================
# PCA Plot with All Conditions Combined
# =============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(dplyr)
  library(RColorBrewer)
  library(cowplot)
  library(patchwork)
  library(pheatmap)
  library(corrplot)
  library(reshape2)
  library(viridis)
})

# Configuration
DATA_DIR <- "105_integrate_samples_within_conditions"
RESULTS_DIR <- "401_pseudobulk_results"
OUTPUT_DIR <- "401_pca_combined"

# Create output directory
if (!dir.exists(OUTPUT_DIR)) {
  dir.create(OUTPUT_DIR, recursive = TRUE)
}

# =============================================================================
# Load and Combine All Conditions
# =============================================================================

cat("Loading all conditions for combined PCA analysis...\n")

# Load all Seurat objects
conditions <- c("condition_2_1", "condition_3_1", "condition_3_2")
seu_list <- list()

for (cond in conditions) {
  cat("Loading", cond, "\n")
  seu_obj <- readRDS(file.path(DATA_DIR, paste0("105_seurat_integrated_", cond, "_pipeline_complete.RDS")))
  
  # Create shortened condition codes
  cond_short <- paste0("C", gsub("condition_", "", cond) |> gsub("_", "", x = _))
  seu_obj$cond_code <- cond_short
  
  # Add condition info to metadata
  seu_obj$condition <- cond
  seu_obj$condition_short <- cond_short
  
  seu_list[[cond]] <- seu_obj
}

# Merge all objects
cat("Merging all conditions...\n")
seu_combined <- merge(seu_list[[1]], y = seu_list[2:length(seu_list)], 
                      add.cell.ids = names(seu_list), project = "Combined_Conditions")

# Set default assay
DefaultAssay(seu_combined) <- "RNA"

# =============================================================================
# Generate Pseudobulk for PCA
# =============================================================================

cat("Generating pseudobulk expression matrix...\n")

# Aggregate expression by condition and sample
pb <- AggregateExpression(
  seu_combined,
  assays = "RNA",
  slot = "counts",
  group.by = c("cond_code", "sample_id"),
  return.seurat = FALSE
)

mat <- pb$RNA

# Build sample metadata
samp <- data.frame(sample = colnames(mat))
samp$cond_code <- sub("^(C\\d+)_.*$", "\\1", samp$sample)
samp$sample_id <- sub("^(C\\d+)_", "", samp$sample)
samp$cond_code <- factor(samp$cond_code, levels = c("C21", "C31", "C32"))

cat("Sample distribution:\n")
print(table(samp$cond_code))

# =============================================================================
# Create PCA Plots
# =============================================================================

cat("Creating PCA plots...\n")

# Convert to SingleCellExperiment for PCA
library(SingleCellExperiment)
library(scater)

# Create SCE object
sce <- SingleCellExperiment(
  assays = list(counts = mat),
  colData = samp
)

# Add log-transformed counts
logcounts(sce) <- log2(counts(sce) + 1)

# Run PCA
sce <- runPCA(sce, ncomponents = 10)

# Get PCA results
pca_data <- reducedDim(sce, "PCA")
colnames(pca_data) <- paste0("PC", 1:ncol(pca_data))

# Combine with metadata
pca_df <- data.frame(
  sample = samp$sample,
  condition = samp$cond_code,
  sample_id = samp$sample_id,
  pca_data
)

# =============================================================================
# 1. PCA by Condition
# =============================================================================

pca_condition <- ggplot(pca_df, aes(x = PC1, y = PC2, color = condition)) +
  geom_point(size = 4, alpha = 0.8) +
  geom_text(aes(label = sample_id), hjust = 1.5, vjust = 0.5, size = 3) +
  labs(
    title = "PCA by Condition - All Samples Combined",
    subtitle = "Pseudobulk expression analysis",
    x = paste0("PC1 (", round(attr(pca_data, "percentVar")[1], 1), "% variance)"),
    y = paste0("PC2 (", round(attr(pca_data, "percentVar")[2], 1), "% variance)"),
    color = "Condition"
  ) +
  theme_bw(base_size = 12) +
  theme(legend.position = "top") +
  scale_color_brewer(palette = "Set2")

# =============================================================================
# 2. PCA by Sample
# =============================================================================

pca_sample <- ggplot(pca_df, aes(x = PC1, y = PC2, color = sample_id)) +
  geom_point(size = 4, alpha = 0.8) +
  geom_text(aes(label = condition), hjust = 1.5, vjust = 0.5, size = 3) +
  labs(
    title = "PCA by Sample - All Conditions Combined",
    subtitle = "Pseudobulk expression analysis",
    x = paste0("PC1 (", round(attr(pca_data, "percentVar")[1], 1), "% variance)"),
    y = paste0("PC2 (", round(attr(pca_data, "percentVar")[2], 1), "% variance)"),
    color = "Sample"
  ) +
  theme_bw(base_size = 12) +
  theme(legend.position = "top") +
  scale_color_manual(values = rainbow(length(unique(pca_df$sample_id))))

# =============================================================================
# 3. PCA with Both Color and Shape
# =============================================================================

pca_combined <- ggplot(pca_df, aes(x = PC1, y = PC2, color = condition, shape = sample_id)) +
  geom_point(size = 4, alpha = 0.8) +
  geom_text(aes(label = paste(condition, sample_id)), hjust = 1.5, vjust = 0.5, size = 3) +
  labs(
    title = "PCA - Condition and Sample Combined",
    subtitle = "Pseudobulk expression analysis",
    x = paste0("PC1 (", round(attr(pca_data, "percentVar")[1], 1), "% variance)"),
    y = paste0("PC2 (", round(attr(pca_data, "percentVar")[2], 1), "% variance)"),
    color = "Condition",
    shape = "Sample"
  ) +
  theme_bw(base_size = 12) +
  theme(legend.position = "top") +
  scale_color_brewer(palette = "Set2") +
  scale_shape_manual(values = rep(c(15, 16, 17, 18, 19, 20, 21, 22), length.out = length(unique(pca_df$sample_id))))

# =============================================================================
# 4. PC1 vs PC3 Plot
# =============================================================================

pca_pc1_pc3 <- ggplot(pca_df, aes(x = PC1, y = PC3, color = condition)) +
  geom_point(size = 4, alpha = 0.8) +
  geom_text(aes(label = sample_id), hjust = 1.5, vjust = 0.5, size = 3) +
  labs(
    title = "PCA PC1 vs PC3 - All Conditions",
    subtitle = "Pseudobulk expression analysis",
    x = paste0("PC1 (", round(attr(pca_data, "percentVar")[1], 1), "% variance)"),
    y = paste0("PC3 (", round(attr(pca_data, "percentVar")[3], 1), "% variance)"),
    color = "Condition"
  ) +
  theme_bw(base_size = 12) +
  theme(legend.position = "top") +
  scale_color_brewer(palette = "Set2")

# =============================================================================
# 5. Variance Explained Plot
# =============================================================================

variance_data <- data.frame(
  PC = 1:length(attr(pca_data, "percentVar")),
  Variance = attr(pca_data, "percentVar")
)

variance_plot <- ggplot(variance_data, aes(x = PC, y = Variance)) +
  geom_bar(stat = "identity", fill = "steelblue", alpha = 0.7) +
  geom_text(aes(label = round(Variance, 1)), vjust = -0.5, size = 3) +
  labs(
    title = "Variance Explained by Principal Components",
    x = "Principal Component",
    y = "Variance Explained (%)"
  ) +
  theme_bw(base_size = 12) +
  scale_x_continuous(breaks = 1:nrow(variance_data))

# =============================================================================
# 6. Multi-panel PCA Summary
# =============================================================================

pca_summary <- plot_grid(
  pca_condition + theme(legend.position = "none"),
  pca_sample + theme(legend.position = "none"),
  pca_combined + theme(legend.position = "none"),
  pca_pc1_pc3 + theme(legend.position = "none"),
  ncol = 2, nrow = 2,
  labels = c("A", "B", "C", "D"),
  label_size = 12
)

# Add legends
legend_condition <- get_legend(pca_condition)
legend_sample <- get_legend(pca_sample)

# Combine with legends
pca_summary_with_legends <- plot_grid(
  pca_summary,
  plot_grid(legend_condition, legend_sample, ncol = 2),
  nrow = 2,
  rel_heights = c(4, 1)
)

# =============================================================================
# Sample Comparison Analysis
# =============================================================================

cat("Creating sample comparison plots...\n")

# =============================================================================
# 7. Sample Distance Matrix
# =============================================================================

# Calculate Euclidean distance between samples
mat_matrix <- as.matrix(mat)
sample_distances <- stats::dist(t(mat_matrix))
dist_matrix <- as.matrix(sample_distances)

# Create annotation for heatmap
annotation_df <- data.frame(
  Condition = samp$cond_code,
  Sample_ID = samp$sample_id
)
rownames(annotation_df) <- colnames(mat)

# Distance heatmap
distance_heatmap <- pheatmap(
  dist_matrix,
  annotation_col = annotation_df,
  annotation_row = annotation_df,
  main = "Sample Distance Matrix",
  color = colorRampPalette(c("white", "blue"))(100),
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  show_rownames = TRUE,
  show_colnames = TRUE,
  fontsize = 8
)

# =============================================================================
# 8. Sample Correlation Matrix
# =============================================================================

# Calculate Pearson correlation between samples
mat_matrix <- as.matrix(mat)
cor_matrix <- stats::cor(mat_matrix, method = "pearson")

# Correlation heatmap
correlation_heatmap <- pheatmap(
  cor_matrix,
  annotation_col = annotation_df,
  annotation_row = annotation_df,
  main = "Sample Correlation Matrix",
  color = colorRampPalette(c("blue", "white", "red"))(100),
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  show_rownames = TRUE,
  show_colnames = TRUE,
  fontsize = 8,
  breaks = seq(-1, 1, length.out = 101)
)

# =============================================================================
# 9. Sample Expression Distribution
# =============================================================================

# Calculate mean expression per sample
sample_means <- colMeans(mat_matrix)
sample_means_df <- data.frame(
  Sample = names(sample_means),
  Mean_Expression = sample_means,
  Condition = samp$cond_code,
  Sample_ID = samp$sample_id
)

# Mean expression plot
mean_expr_plot <- ggplot(sample_means_df, aes(x = Sample, y = Mean_Expression, fill = Condition)) +
  geom_bar(stat = "identity", alpha = 0.8) +
  labs(
    title = "Mean Expression per Sample",
    x = "Sample",
    y = "Mean Expression",
    fill = "Condition"
  ) +
  theme_bw(base_size = 12) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  scale_fill_brewer(palette = "Set2")

# =============================================================================
# 10. Sample Expression Boxplot
# =============================================================================

# Reshape data for boxplot
expr_long <- reshape2::melt(mat_matrix)
colnames(expr_long) <- c("Gene", "Sample", "Expression")
expr_long$Condition <- samp$cond_code[match(expr_long$Sample, samp$sample)]
expr_long$Sample_ID <- samp$sample_id[match(expr_long$Sample, samp$sample)]

# Expression distribution boxplot
expr_boxplot <- ggplot(expr_long, aes(x = Sample, y = log2(Expression + 1), fill = Condition)) +
  geom_boxplot(alpha = 0.7) +
  labs(
    title = "Expression Distribution per Sample",
    x = "Sample",
    y = "Log2(Expression + 1)",
    fill = "Condition"
  ) +
  theme_bw(base_size = 12) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  scale_fill_brewer(palette = "Set2")

# =============================================================================
# 11. Sample Clustering Dendrogram (Simplified)
# =============================================================================

# Create hierarchical clustering
hc <- hclust(sample_distances, method = "ward.D2")

# Create a simple dendrogram plot using base R
dendro_plot <- function() {
  plot(hc, main = "Sample Clustering Dendrogram", xlab = "Samples", ylab = "Distance")
}

# =============================================================================
# 12. MDS Plot (Multidimensional Scaling)
# =============================================================================

# Perform MDS
mds_result <- stats::cmdscale(sample_distances, k = 2)
mds_df <- data.frame(
  Sample = rownames(mds_result),
  MDS1 = mds_result[, 1],
  MDS2 = mds_result[, 2],
  Condition = samp$cond_code,
  Sample_ID = samp$sample_id
)

# MDS plot
mds_plot <- ggplot(mds_df, aes(x = MDS1, y = MDS2, color = Condition)) +
  geom_point(size = 4, alpha = 0.8) +
  geom_text(aes(label = Sample_ID), hjust = 1.5, vjust = 0.5, size = 3) +
  labs(
    title = "Multidimensional Scaling (MDS) Plot",
    subtitle = "Based on sample distances",
    x = "MDS Dimension 1",
    y = "MDS Dimension 2",
    color = "Condition"
  ) +
  theme_bw(base_size = 12) +
  theme(legend.position = "top") +
  scale_color_brewer(palette = "Set2")

# =============================================================================
# 13. Sample Similarity Network
# =============================================================================

# Calculate similarity (1 - normalized distance)
max_dist <- max(dist_matrix)
similarity_matrix <- 1 - (dist_matrix / max_dist)

# Create similarity heatmap
similarity_heatmap <- pheatmap(
  similarity_matrix,
  annotation_col = annotation_df,
  annotation_row = annotation_df,
  main = "Sample Similarity Matrix",
  color = colorRampPalette(c("white", "yellow", "red"))(100),
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  show_rownames = TRUE,
  show_colnames = TRUE,
  fontsize = 8
)

# =============================================================================
# 14. Condition-wise Expression Comparison
# =============================================================================

# Calculate mean expression per condition
condition_means <- aggregate(t(mat_matrix), by = list(Condition = samp$cond_code), FUN = mean)
condition_means_long <- reshape2::melt(condition_means, id.vars = "Condition")
colnames(condition_means_long) <- c("Condition", "Gene", "Mean_Expression")

# Sample subset for visualization (top variable genes)
gene_vars <- apply(mat_matrix, 1, var)
top_var_genes <- names(sort(gene_vars, decreasing = TRUE))[1:100]
condition_means_subset <- condition_means_long[condition_means_long$Gene %in% top_var_genes, ]

# Condition comparison plot
condition_comparison <- ggplot(condition_means_subset, aes(x = Condition, y = log2(Mean_Expression + 1), fill = Condition)) +
  geom_boxplot(alpha = 0.7) +
  labs(
    title = "Expression Comparison Between Conditions",
    subtitle = "Top 100 most variable genes",
    x = "Condition",
    y = "Log2(Mean Expression + 1)",
    fill = "Condition"
  ) +
  theme_bw(base_size = 12) +
  scale_fill_brewer(palette = "Set2")

# =============================================================================
# 15. Multi-panel Sample Summary
# =============================================================================

sample_summary <- plot_grid(
  mean_expr_plot + theme(legend.position = "none"),
  expr_boxplot + theme(legend.position = "none"),
  mds_plot + theme(legend.position = "none"),
  condition_comparison + theme(legend.position = "none"),
  ncol = 2, nrow = 2,
  labels = c("A", "B", "C", "D"),
  label_size = 12
)

# Add legends
legend_condition <- get_legend(mean_expr_plot)

# Combine with legend
sample_summary_with_legend <- plot_grid(
  sample_summary,
  legend_condition,
  nrow = 2,
  rel_heights = c(4, 1)
)

# =============================================================================
# Save Plots
# =============================================================================

cat("Saving PCA and sample comparison plots...\n")

# Save PCA plots
ggsave(file.path(OUTPUT_DIR, "pca_by_condition.pdf"), 
       pca_condition, width = 10, height = 8)

ggsave(file.path(OUTPUT_DIR, "pca_by_sample.pdf"), 
       pca_sample, width = 10, height = 8)

ggsave(file.path(OUTPUT_DIR, "pca_combined.pdf"), 
       pca_combined, width = 12, height = 8)

ggsave(file.path(OUTPUT_DIR, "pca_pc1_pc3.pdf"), 
       pca_pc1_pc3, width = 10, height = 8)

ggsave(file.path(OUTPUT_DIR, "variance_explained.pdf"), 
       variance_plot, width = 10, height = 8)

ggsave(file.path(OUTPUT_DIR, "pca_summary.pdf"), 
       pca_summary_with_legends, width = 15, height = 12)

# Save sample comparison plots
ggsave(file.path(OUTPUT_DIR, "mean_expression_per_sample.pdf"), 
       mean_expr_plot, width = 12, height = 8)

ggsave(file.path(OUTPUT_DIR, "expression_distribution_boxplot.pdf"), 
       expr_boxplot, width = 12, height = 8)

ggsave(file.path(OUTPUT_DIR, "mds_plot.pdf"), 
       mds_plot, width = 10, height = 8)

ggsave(file.path(OUTPUT_DIR, "condition_comparison.pdf"), 
       condition_comparison, width = 10, height = 8)

ggsave(file.path(OUTPUT_DIR, "sample_summary.pdf"), 
       sample_summary_with_legend, width = 15, height = 12)

# Save heatmaps
pdf(file.path(OUTPUT_DIR, "sample_distance_heatmap.pdf"), width = 10, height = 8)
print(distance_heatmap)
dev.off()

pdf(file.path(OUTPUT_DIR, "sample_correlation_heatmap.pdf"), width = 10, height = 8)
print(correlation_heatmap)
dev.off()

pdf(file.path(OUTPUT_DIR, "sample_similarity_heatmap.pdf"), width = 10, height = 8)
print(similarity_heatmap)
dev.off()

# Save dendrogram
pdf(file.path(OUTPUT_DIR, "sample_dendrogram.pdf"), width = 10, height = 8)
dendro_plot()
dev.off()

# Save data files
write.csv(pca_df, file.path(OUTPUT_DIR, "pca_data.csv"), row.names = FALSE)
write.csv(variance_data, file.path(OUTPUT_DIR, "variance_data.csv"), row.names = FALSE)
write.csv(sample_means_df, file.path(OUTPUT_DIR, "sample_means.csv"), row.names = FALSE)
write.csv(mds_df, file.path(OUTPUT_DIR, "mds_data.csv"), row.names = FALSE)
write.csv(dist_matrix, file.path(OUTPUT_DIR, "distance_matrix.csv"))
write.csv(cor_matrix, file.path(OUTPUT_DIR, "correlation_matrix.csv"))

# =============================================================================
# Summary Statistics
# =============================================================================

cat("\nPCA Analysis Summary:\n")
cat(paste(rep("=", 50), collapse = ""), "\n")
cat("Total samples:", nrow(pca_df), "\n")
cat("Conditions:", paste(unique(pca_df$condition), collapse = ", "), "\n")
cat("Samples per condition:\n")
print(table(pca_df$condition))

cat("\nVariance explained by first 5 PCs:\n")
print(head(variance_data, 5))

cat("\nPC1 and PC2 coordinates:\n")
print(pca_df[, c("sample", "condition", "PC1", "PC2")])

cat("\nCOMPREHENSIVE ANALYSIS SUMMARY:\n")
cat(paste(rep("=", 60), collapse = ""), "\n")
cat("PCA Analysis:\n")
cat("  • PCA by condition - Shows condition clustering\n")
cat("  • PCA by sample - Shows individual sample positions\n")
cat("  • PCA combined - Color by condition, shape by sample\n")
cat("  • PC1 vs PC3 - Alternative dimensionality view\n")
cat("  • Variance explained - Contribution of each PC\n")
cat("  • PCA summary - Multi-panel overview\n\n")

cat("Sample Comparison Analysis:\n")
cat("  • Distance matrix - Euclidean distances between samples\n")
cat("  • Correlation matrix - Pearson correlations between samples\n")
cat("  • Similarity matrix - Sample similarity scores\n")
cat("  • Mean expression - Average expression per sample\n")
cat("  • Expression distribution - Boxplots per sample\n")
cat("  • MDS plot - Multidimensional scaling visualization\n")
cat("  • Condition comparison - Expression differences between conditions\n")
cat("  • Sample summary - Multi-panel sample overview\n\n")

cat("Data Files:\n")
cat("  • PCA coordinates and variance data\n")
cat("  • Sample means and MDS coordinates\n")
cat("  • Distance and correlation matrices\n\n")

cat("All plots and data saved to:", OUTPUT_DIR, "\n")
cat("Analysis completed successfully!\n")
