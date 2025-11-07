library(Seurat)
library(scuttle)
library(SingleCellExperiment)
library(ggrepel)

suppressPackageStartupMessages({
  library(DESeq2)
  library(edgeR)
  library(ggplot2)
  library(pheatmap)
  library(tidyr); library(dplyr)
  library(limma)
  library(gprofiler2)
})

OUTPUT_DIR <- "401A_pseudobulk_results_condition_3_1_vs_3_2_day5"
if (!dir.exists(OUTPUT_DIR)) {
  dir.create(OUTPUT_DIR, recursive = TRUE)
}

cond_3_1 <- readRDS("105_integrate_samples_within_conditions/105_seurat_integrated_condition_3_1_pipeline_complete.RDS")
cond_3_2 <- readRDS("105_integrate_samples_within_conditions/105_seurat_integrated_condition_3_2_pipeline_complete.RDS")

DefaultAssay(cond_3_1) <- "RNA"
DefaultAssay(cond_3_2) <- "RNA"

# Filter for 1 & 2 with the sample id prefix 5_3_1 for condition 3_1 and 5_3_2 for condition 3_2
cond_5_3_1 <- subset(cond_3_1, grepl("^5_3_1", sample_id))
cond_5_3_2 <- subset(cond_3_2, grepl("^5_3_2", sample_id))

# Merge the two conditions
seu_all <- merge(cond_5_3_1, y = cond_5_3_2, project = "cond_5_3_1_vs_cond_5_3_2")
DefaultAssay(seu_all) <- "RNA"

# Remove cond_3_1 and cond_3_2 from the environment
rm(cond_3_1, cond_3_2)

# Aggregate the expression matrix
pb <- AggregateExpression(
  seu_all,
  assays = "RNA",
  slot = "counts",
  group.by = c("condition","seurat_clusters"),
  return.seurat = FALSE
)

mat <- pb$RNA

# Build sample metadata
samp <- data.frame(sample = colnames(mat))
# Sample condition is the condition of the sample - part before the _
samp$condition <- sub("^([^_]+)_.*$", "\\1", samp$sample)
# Replace - with _
samp$condition <- gsub("-", "_", samp$condition)
samp$condition <- factor(samp$condition, levels = c("condition_3_1", "condition_3_2"))
# Part after the _ is the seurat_clusters prefixed with C
samp$seurat_clusters <- paste0("C", sub("^.*_", "", samp$sample))
samp$seurat_clusters <- factor(samp$seurat_clusters)

# Get results from DESeq2
dds <- DESeqDataSetFromMatrix(countData = round(mat), colData = samp, design = ~ condition)
dds <- DESeq(dds)

# Get results
res <- results(dds)
#res <- lfcShrink(dds, coef = "condition_3_2_vs_3_1", type = "apeglm")
res <- as.data.frame(res)

# Save results
write.csv(res, file.path(OUTPUT_DIR, "401A_pseudobulk_minimal_only_120hr_results.csv"))

# Create a volcano plot
ggplot(res, aes(x = log2FoldChange, y = -log10(pvalue), color = pvalue <= 0.05)) +
  geom_point(alpha = 0.6, size = 1) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  labs(title = "Volcano plot (DESeq2, pvalue <= 0.05)",
       x = "log2FC (3_2 vs 3_1)", y = "-log10(pvalue)") +
  theme_bw(base_size = 11) +
  theme(legend.position = "top")

# Save the plot
ggsave(file.path(OUTPUT_DIR, "401A_pseudobulk_minimal_only_120hr_volcano_plot.pdf"), width = 8, height = 6)

# Plot the enhanced volcano plot with gene labels
volcano_enhanced <- res |>
  mutate(!is.na(pvalue) & pvalue <= 0.05, gene_label = ifelse(!is.na(pvalue) & pvalue <= 0.05, rownames(res), ""))

ggplot(volcano_enhanced, aes(x = log2FoldChange, y = -log10(pvalue), color = !is.na(pvalue) & pvalue <= 0.05)) +
  geom_point(alpha = 0.6, size = 1) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  labs(title = "Enhanced volcano plot (DESeq2, pvalue <= 0.05)",
       x = "log2FC (3_2 vs 3_1)", y = "-log10(pvalue)") +
  theme_bw(base_size = 11) +
  theme(legend.position = "top") +
  geom_text_repel(aes(label = gene_label), size = 3, max.overlaps = 20, box.padding = 0.5, point.padding = 0.3, na.rm = TRUE)

# Save the plot
ggsave(file.path(OUTPUT_DIR, "401A_pseudobulk_minimal_only_120hr_volcano_plot_enhanced.pdf"), width = 8, height = 6)

# Plot the effect size vs significance scatter plot
ggplot(volcano_enhanced, aes(x = abs(log2FoldChange), y = -log10(pvalue))) +
  geom_point(alpha = 0.6, size = 1) +
  geom_vline(xintercept = 1, linetype = "dashed") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  labs(title = "Effect size vs significance scatter plot (DESeq2, pvalue <= 0.05)",
       x = "Absolute log2FC (3_2 vs 3_1)", y = "-log10(pvalue)") +
  theme_bw(base_size = 11) +
  theme(legend.position = "top")

# Save the plot
ggsave(file.path(OUTPUT_DIR, "401A_pseudobulk_minimal_only_120hr_effect_size_vs_significance_scatter_plot.pdf"), width = 8, height = 6)

# Plot the histogram of p-values
ggplot(res, aes(x = pvalue)) +
  geom_histogram(bins = 50, fill = "lightblue", alpha = 0.7) +
  labs(title = "Histogram of p-values (DESeq2)",
       x = "p-value", y = "Frequency") +
  theme_bw(base_size = 11)

# Save the plot
ggsave(file.path(OUTPUT_DIR, "401A_pseudobulk_minimal_only_120hr_pvalue_histogram.pdf"), width = 8, height = 6)

# Plot the histogram of log2FoldChange
ggplot(res, aes(x = log2FoldChange)) +
  geom_histogram(bins = 50, fill = "lightgreen", alpha = 0.7) +
  labs(title = "Histogram of log2FoldChange (DESeq2)",
       x = "log2FoldChange", y = "Frequency") +
  theme_bw(base_size = 11)

# Save the plot
ggsave(file.path(OUTPUT_DIR, "401A_pseudobulk_minimal_only_120hr_log2FoldChange_histogram.pdf"), width = 8, height = 6)

# Plot top 10 up and down regulated genes
res2 <- as.data.frame(res)
top_up <- res2 |>
  filter(log2FoldChange > 0) |>
  arrange(desc(log2FoldChange)) |>
  head(10)
top_down <- res2 |>
  filter(log2FoldChange < 0) |>
  arrange(log2FoldChange) |>
  head(10)

top_genes_data <- rbind(
  data.frame(top_up, Direction = "Upregulated"),
  data.frame(top_down, Direction = "Downregulated")
)

ggplot(top_genes_data, aes(x = reorder(rownames(top_genes_data), log2FoldChange), y = log2FoldChange, fill = Direction)) +
  geom_bar(stat = "identity") +
  coord_flip() +
  labs(title = "Top 10 Up and Down Regulated Genes Bar Plot (DESeq2)",
       x = "Gene",
       y = "Log2 Fold Change",
       fill = "Direction") +
  theme_bw(base_size = 12) +
  scale_fill_manual(values = c("Upregulated" = "red", "Downregulated" = "blue"))

# Save the plot
ggsave(file.path(OUTPUT_DIR, "401A_pseudobulk_minimal_only_120hr_top_10_up_down_regulated_genes_bar_plot.pdf"), width = 8, height = 6)

# Plot heatmap of expression for the top 10 up and down regulated genes
vsd <- vst(dds, blind = FALSE)
top_genes <- rownames(top_genes_data)
ann <- data.frame(condition = colData(vsd)$condition)
rownames(ann) <- colnames(vsd)
mat_vst <- assay(vsd)[top_genes, , drop=FALSE]

# Plot heatmap of expression for the top 10 up and down regulated genes
pheatmap(mat_vst, scale="row", annotation_col=ann, cluster_cols = F,
         show_rownames=TRUE, main="Top 10 Up and Down Regulated Genes Expression Heatmap (VST, row-scaled)")

# Save the plot
ggsave(file.path(OUTPUT_DIR, "401A_pseudobulk_minimal_only_120hr_top_10_up_down_regulated_genes_expression_heatmap.pdf"), width = 8, height = 6)

# Let's run the simple enrichment analysis for the up-regulated genes from the condition 3_1 with log2FoldChange > 1 and pvalue < 0.05
