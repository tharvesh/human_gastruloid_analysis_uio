library(dplyr)
library(Seurat)
library(patchwork)
library(here)
library(ggplot2)
library(dittoSeq)

plot_top10_markers <- function(seurat_obj) {
  
  # Step 1: Join layers (safe for Seurat v5)
  seurat_obj <- SeuratObject::JoinLayers(seurat_obj)
  
  # Step 2: Find markers
  markers <- FindAllMarkers(seurat_obj,
                            only.pos = TRUE,
                            min.pct = 0.25,
                            logfc.threshold = 0.25)
  
  # Step 3: Get top 10 markers per cluster
  top10 <- markers %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC)
  
  # Step 4: Unique feature list
  unique_features <- unique(top10$gene)
  
  # Step 5: Plot
  p <- DotPlot(seurat_obj, features = unique_features, group.by = "seurat_clusters") +
    coord_flip() +
    theme(axis.text.y = element_text(size = 10)) +
    ggtitle("Top 10 Markers per Cluster")
  
  return(p)
}

seurat_list_feature_count_filtered_mt_filtered <- readRDS(file = "101_QC/101_seurat_list_feature_count_filtered_mt_filtered.RDS")

# Plot the violin plot for nFeature_RNA, nCount_RNA, and percent.mt for each sample and save the plot to a png file in 102_rm_low_quality_cluster_each_sample
# Create output directory - 102_rm_low_quality_cluster_each_sample if it doesn't exist
if (!dir.exists("102_rm_low_quality_cluster_each_sample")) dir.create("102_rm_low_quality_cluster_each_sample")

for (sample_id in names(seurat_list_feature_count_filtered_mt_filtered)) {
  cat("Plotting violin plot for", sample_id, "\n")
  
  # Create publication-quality plot
  p <- VlnPlot(seurat_list_feature_count_filtered_mt_filtered[[sample_id]], 
               features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), 
               ncol = 3,
               pt.size = 0.1,
               cols = "steelblue") +
    theme_minimal() +
    theme(
      plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
      axis.title = element_text(size = 14, face = "bold"),
      axis.text = element_text(size = 12),
      axis.text.x = element_text(angle = 45, hjust = 1),
      strip.text = element_text(size = 14, face = "bold"),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      legend.position = "none"
    ) 
  
  # Save as PDF for publication
  pdf(file = paste0("102_rm_low_quality_cluster_each_sample/102_rm_low_quality_cluster_each_sample_qc_violin_", sample_id, ".pdf"), 
      width = 12, height = 6)
  print(p)
  dev.off()
}

# Plot FeatureScatter plot for nCount_RNA and nFeature_RNA for each sample and save the plot to a png file in 102_rm_low_quality_cluster_each_sample
# Same style as above
for (sample_id in names(seurat_list_feature_count_filtered_mt_filtered)) {
  cat("Plotting FeatureScatter plot for", sample_id, "\n")
  p <- FeatureScatter(seurat_list_feature_count_filtered_mt_filtered[[sample_id]], feature1 = "nCount_RNA", feature2 = "nFeature_RNA") +
    theme_minimal() +
    theme(
      plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
      axis.title = element_text(size = 14, face = "bold"),
      axis.text = element_text(size = 12),
      axis.text.x = element_text(angle = 45, hjust = 1),
      strip.text = element_text(size = 14, face = "bold"),
      panel.grid.major = element_line(color = "grey80"),
      panel.grid.minor = element_line(color = "grey90"),
      legend.position = "none"
    )
  pdf(file = paste0("102_rm_low_quality_cluster_each_sample/102_rm_low_quality_cluster_each_sample_feature_scatter_", sample_id, ".pdf"), 
      width = 8, height = 8)
  print(p)
  dev.off()
}

# Normalize and find variable features the data for each sample
for (sample_id in names(seurat_list_feature_count_filtered_mt_filtered)) {
  cat("Normalizing data for", sample_id, "\n")
  seurat_list_feature_count_filtered_mt_filtered[[sample_id]] <- NormalizeData(seurat_list_feature_count_filtered_mt_filtered[[sample_id]], normalization.method = "LogNormalize", scale.factor = 10000)
  seurat_list_feature_count_filtered_mt_filtered[[sample_id]] <- FindVariableFeatures(seurat_list_feature_count_filtered_mt_filtered[[sample_id]], selection.method = "vst", nfeatures = 2000)
}

# Scale the data for each sample
for (sample_id in names(seurat_list_feature_count_filtered_mt_filtered)) {
  cat("Scaling data for", sample_id, "\n")
  seurat_list_feature_count_filtered_mt_filtered[[sample_id]] <- ScaleData(seurat_list_feature_count_filtered_mt_filtered[[sample_id]])
}

# Run PCA for each sample
for (sample_id in names(seurat_list_feature_count_filtered_mt_filtered)) {
  cat("Running PCA for", sample_id, "\n")
  seurat_list_feature_count_filtered_mt_filtered[[sample_id]] <- RunPCA(seurat_list_feature_count_filtered_mt_filtered[[sample_id]], features = VariableFeatures(object = seurat_list_feature_count_filtered_mt_filtered[[sample_id]]))
}

# Plot elbow plot for each sample
for (sample_id in names(seurat_list_feature_count_filtered_mt_filtered)) {
  cat("Plotting elbow plot for", sample_id, "\n")
  pdf(file = paste0("102_rm_low_quality_cluster_each_sample/102_rm_low_quality_cluster_each_sample_elbow_plot_", sample_id, ".pdf"), 
      width = 8, height = 8)
  print(ElbowPlot(seurat_list_feature_count_filtered_mt_filtered[[sample_id]]))
  dev.off()
}

# Cluster the data for each sample
for (sample_id in names(seurat_list_feature_count_filtered_mt_filtered)) {
  cat("Clustering data for", sample_id, "\n")
  seurat_list_feature_count_filtered_mt_filtered[[sample_id]] <- FindNeighbors(seurat_list_feature_count_filtered_mt_filtered[[sample_id]], dims = 1:15)
  seurat_list_feature_count_filtered_mt_filtered[[sample_id]] <- FindClusters(seurat_list_feature_count_filtered_mt_filtered[[sample_id]], resolution = 0.5)
}

# Run UMAP for each sample
for (sample_id in names(seurat_list_feature_count_filtered_mt_filtered)) {
  cat("Running UMAP for", sample_id, "\n")
  seurat_list_feature_count_filtered_mt_filtered[[sample_id]] <- RunUMAP(seurat_list_feature_count_filtered_mt_filtered[[sample_id]], dims = 1:15)
}

# Plot UMAP for each sample
for (sample_id in names(seurat_list_feature_count_filtered_mt_filtered)) {
  cat("Plotting UMAP for", sample_id, "\n")
  pdf(file = paste0("102_rm_low_quality_cluster_each_sample/102_rm_low_quality_cluster_each_sample_umap_", sample_id, ".pdf"), 
      width = 8, height = 8)
  print(DimPlot(seurat_list_feature_count_filtered_mt_filtered[[sample_id]], reduction = "umap"))
  dev.off()
}

# Plot violin plot for each sample by cluster and nFeature_RNA
for (sample_id in names(seurat_list_feature_count_filtered_mt_filtered)) {
  cat("Plotting violin plot for", sample_id, "\n")
  pdf(file = paste0("102_rm_low_quality_cluster_each_sample/102_rm_low_quality_cluster_each_sample_violin_plot_nFeature_RNA_", sample_id, ".pdf"), 
      width = 8, height = 8)
  print(VlnPlot(seurat_list_feature_count_filtered_mt_filtered[[sample_id]], features = "nFeature_RNA", group.by = "seurat_clusters"))
  dev.off()
}

# Plot violin plot for each sample by cluster and nCount_RNA
for (sample_id in names(seurat_list_feature_count_filtered_mt_filtered)) {
  cat("Plotting violin plot for", sample_id, "\n")
  pdf(file = paste0("102_rm_low_quality_cluster_each_sample/102_rm_low_quality_cluster_each_sample_violin_plot_nCount_RNA_", sample_id, ".pdf"), 
      width = 8, height = 8)
  print(VlnPlot(seurat_list_feature_count_filtered_mt_filtered[[sample_id]], features = "nCount_RNA", group.by = "seurat_clusters"))
  dev.off()
}

# Plot violin plot for each sample by cluster and percent.mt
for (sample_id in names(seurat_list_feature_count_filtered_mt_filtered)) {
  cat("Plotting violin plot for", sample_id, "\n")
  pdf(file = paste0("102_rm_low_quality_cluster_each_sample/102_rm_low_quality_cluster_each_sample_violin_plot_percent.mt_", sample_id, ".pdf"), 
      width = 8, height = 8)
  print(VlnPlot(seurat_list_feature_count_filtered_mt_filtered[[sample_id]], features = "percent.mt", group.by = "seurat_clusters"))
  dev.off()
}

# Regress out the cell cycle for each sample
for (sample_id in names(seurat_list_feature_count_filtered_mt_filtered)) {
  cat("Regressing out cell cycle for", sample_id, "\n")
  seurat_list_feature_count_filtered_mt_filtered[[sample_id]] <- CellCycleScoring(seurat_list_feature_count_filtered_mt_filtered[[sample_id]], s.features = cc.genes$s.genes, g2m.features = cc.genes$g2m.genes)
  seurat_list_feature_count_filtered_mt_filtered[[sample_id]] <- ScaleData(seurat_list_feature_count_filtered_mt_filtered[[sample_id]], vars.to.regress = c("S.Score", "G2M.Score"))
}

# Run PCA for each sample
for (sample_id in names(seurat_list_feature_count_filtered_mt_filtered)) {
  cat("Running PCA for", sample_id, "\n")
  seurat_list_feature_count_filtered_mt_filtered[[sample_id]] <- RunPCA(seurat_list_feature_count_filtered_mt_filtered[[sample_id]], features = VariableFeatures(object = seurat_list_feature_count_filtered_mt_filtered[[sample_id]]))
}


# Cluster the data for each sample
for (sample_id in names(seurat_list_feature_count_filtered_mt_filtered)) {
  cat("Clustering data for", sample_id, "\n")
  seurat_list_feature_count_filtered_mt_filtered[[sample_id]] <- FindNeighbors(seurat_list_feature_count_filtered_mt_filtered[[sample_id]], dims = 1:15)
  seurat_list_feature_count_filtered_mt_filtered[[sample_id]] <- FindClusters(seurat_list_feature_count_filtered_mt_filtered[[sample_id]], resolution = 0.5)
}

# Run UMAP for each sample
for (sample_id in names(seurat_list_feature_count_filtered_mt_filtered)) {
  cat("Running UMAP for", sample_id, "\n")
  seurat_list_feature_count_filtered_mt_filtered[[sample_id]] <- RunUMAP(seurat_list_feature_count_filtered_mt_filtered[[sample_id]], dims = 1:15)
}

# Plot UMAP for each sample
for (sample_id in names(seurat_list_feature_count_filtered_mt_filtered)) {
  cat("Plotting UMAP for", sample_id, "\n")
  pdf(file = paste0("102_rm_low_quality_cluster_each_sample/102_rm_low_quality_cluster_each_sample_umap_cell_cycle_regressed_", sample_id, ".pdf"), 
      width = 8, height = 8)
  print(DimPlot(seurat_list_feature_count_filtered_mt_filtered[[sample_id]], reduction = "umap"))
  dev.off()
}

# Plot violin plot for each sample by cluster and nFeature_RNA
for (sample_id in names(seurat_list_feature_count_filtered_mt_filtered)) {
  cat("Plotting violin plot for", sample_id, "\n")
  pdf(file = paste0("102_rm_low_quality_cluster_each_sample/102_rm_low_quality_cluster_each_sample_violin_plot_nFeature_RNA_cell_cycle_regressed_", sample_id, ".pdf"), 
      width = 8, height = 8)
  print(VlnPlot(seurat_list_feature_count_filtered_mt_filtered[[sample_id]], features = "nFeature_RNA", group.by = "seurat_clusters"))
  dev.off()
}

# Plot violin plot for each sample by cluster and nCount_RNA
for (sample_id in names(seurat_list_feature_count_filtered_mt_filtered)) {
  cat("Plotting violin plot for", sample_id, "\n")
  pdf(file = paste0("102_rm_low_quality_cluster_each_sample/102_rm_low_quality_cluster_each_sample_violin_plot_nCount_RNA_cell_cycle_regressed_", sample_id, ".pdf"), 
      width = 8, height = 8)
  print(VlnPlot(seurat_list_feature_count_filtered_mt_filtered[[sample_id]], features = "nCount_RNA", group.by = "seurat_clusters"))
  dev.off()
}

# Plot violin plot for each sample by cluster and percent.mt
for (sample_id in names(seurat_list_feature_count_filtered_mt_filtered)) {
  cat("Plotting violin plot for", sample_id, "\n")
  pdf(file = paste0("102_rm_low_quality_cluster_each_sample/102_rm_low_quality_cluster_each_sample_violin_plot_percent.mt_cell_cycle_regressed_", sample_id, ".pdf"), 
      width = 8, height = 8)
  print(VlnPlot(seurat_list_feature_count_filtered_mt_filtered[[sample_id]], features = "percent.mt", group.by = "seurat_clusters"))
  dev.off()
}

# Plot UMAP based on the cell cycle scores using DittoBarPlot
for (sample_id in names(seurat_list_feature_count_filtered_mt_filtered)) {
  cat("Plotting UMAP based on the cell cycle scores for", sample_id, "\n")
  pdf(file = paste0("102_rm_low_quality_cluster_each_sample/102_rm_low_quality_cluster_each_sample_umap_cell_cycle_scores_", sample_id, ".pdf"), 
      width = 8, height = 8)
  print(dittoBarPlot(seurat_list_feature_count_filtered_mt_filtered[[sample_id]], group.by = "seurat_clusters",
                     var = "Phase",
                     scale = "percent"))
  dev.off()
}


# Run plot_top10_markers function for each sample
for (sample_id in names(seurat_list_feature_count_filtered_mt_filtered)) {
  cat("Plotting top 10 markers for", sample_id, "\n")
  pdf(file = paste0("102_rm_low_quality_cluster_each_sample/102_rm_low_quality_cluster_each_sample_top10_markers_", sample_id, ".pdf"), 
      width = 8, height = 16)
  print(plot_top10_markers(seurat_list_feature_count_filtered_mt_filtered[[sample_id]]))
  dev.off()
}

# Remove cluster 4 for the sample 2_2_1
seurat_list_feature_count_filtered_mt_filtered[["2_2_1"]] <- subset(seurat_list_feature_count_filtered_mt_filtered[["2_2_1"]], seurat_clusters !=4)  
# Remove cluster 6 for the sample 2_3_1
seurat_list_feature_count_filtered_mt_filtered[["2_3_1"]] <- subset(seurat_list_feature_count_filtered_mt_filtered[["2_3_1"]], seurat_clusters != 6)
# Remove cluster 0 and 4 for the sample 2_3_2
seurat_list_feature_count_filtered_mt_filtered[["2_3_2"]] <- subset(seurat_list_feature_count_filtered_mt_filtered[["2_3_2"]], seurat_clusters != 0 & seurat_clusters != 4)
# Remove cluster 5 and 7 for the sample 3_2_1
seurat_list_feature_count_filtered_mt_filtered[["3_2_1"]] <- subset(seurat_list_feature_count_filtered_mt_filtered[["3_2_1"]], seurat_clusters != 5 & seurat_clusters != 7)
# Remove cluster 7 for 3_3_1
seurat_list_feature_count_filtered_mt_filtered[["3_3_1"]] <- subset(seurat_list_feature_count_filtered_mt_filtered[["3_3_1"]], seurat_clusters != 7)

###

# Remove cluster 0 and 4 for 3_3_2
seurat_list_feature_count_filtered_mt_filtered[["3_3_2"]] <- subset(seurat_list_feature_count_filtered_mt_filtered[["3_3_2"]], seurat_clusters != 0 & seurat_clusters != 4)
# Remove cluster 4 for 4_2_1
seurat_list_feature_count_filtered_mt_filtered[["4_2_1"]] <- subset(seurat_list_feature_count_filtered_mt_filtered[["4_2_1"]], seurat_clusters != 4)

# Remove cluster 5 and 8 for 4_3_1
seurat_list_feature_count_filtered_mt_filtered[["4_3_1"]] <- subset(seurat_list_feature_count_filtered_mt_filtered[["4_3_1"]], seurat_clusters != 5 & seurat_clusters != 8)
# Remove cluster 0, 7 and 8 for 4_3_2
seurat_list_feature_count_filtered_mt_filtered[["4_3_2"]] <- subset(seurat_list_feature_count_filtered_mt_filtered[["4_3_2"]], seurat_clusters != 0 & seurat_clusters != 7 & seurat_clusters != 8)

# Remove cluster 5 for 5_2_1
seurat_list_feature_count_filtered_mt_filtered[["5_2_1"]] <- subset(seurat_list_feature_count_filtered_mt_filtered[["5_2_1"]], seurat_clusters != 5)

# Remove cluster 1 and 7 for 5_3_1
seurat_list_feature_count_filtered_mt_filtered[["5_3_1"]] <- subset(seurat_list_feature_count_filtered_mt_filtered[["5_3_1"]], seurat_clusters != 1 & seurat_clusters != 7)

# Remove cluster 1, 2 and 9 for 5_3_2
seurat_list_feature_count_filtered_mt_filtered[["5_3_2"]] <- subset(seurat_list_feature_count_filtered_mt_filtered[["5_3_2"]], seurat_clusters != 1 & seurat_clusters != 2 & seurat_clusters != 9)

# Remove 4 for CHIR
seurat_list_feature_count_filtered_mt_filtered[["CHIR"]] <- subset(seurat_list_feature_count_filtered_mt_filtered[["CHIR"]], seurat_clusters != 4)

# Remove cluster 3 for RACL
seurat_list_feature_count_filtered_mt_filtered[["RACL"]] <- subset(seurat_list_feature_count_filtered_mt_filtered[["RACL"]], seurat_clusters != 3)

# 3 and 5 for TNKSi
seurat_list_feature_count_filtered_mt_filtered[["TNKSi"]] <- subset(seurat_list_feature_count_filtered_mt_filtered[["TNKSi"]], seurat_clusters != 3 & seurat_clusters != 5)

# 4 for UT
seurat_list_feature_count_filtered_mt_filtered[["UT"]] <- subset(seurat_list_feature_count_filtered_mt_filtered[["UT"]], seurat_clusters != 4)

# Run the pipeline again
for (sample_id in names(seurat_list_feature_count_filtered_mt_filtered)) {
  cat("Running the pipeline again for", sample_id, "\n")
  seurat_list_feature_count_filtered_mt_filtered[[sample_id]] <- NormalizeData(seurat_list_feature_count_filtered_mt_filtered[[sample_id]], normalization.method = "LogNormalize", scale.factor = 10000)
  seurat_list_feature_count_filtered_mt_filtered[[sample_id]] <- FindVariableFeatures(seurat_list_feature_count_filtered_mt_filtered[[sample_id]], selection.method = "vst", nfeatures = 2000)
  seurat_list_feature_count_filtered_mt_filtered[[sample_id]] <- ScaleData(seurat_list_feature_count_filtered_mt_filtered[[sample_id]])
  # Regress out the cell cycle
  seurat_list_feature_count_filtered_mt_filtered[[sample_id]] <- CellCycleScoring(seurat_list_feature_count_filtered_mt_filtered[[sample_id]], s.features = cc.genes$s.genes, g2m.features = cc.genes$g2m.genes)
  seurat_list_feature_count_filtered_mt_filtered[[sample_id]] <- ScaleData(seurat_list_feature_count_filtered_mt_filtered[[sample_id]], vars.to.regress = c("S.Score", "G2M.Score"))
  seurat_list_feature_count_filtered_mt_filtered[[sample_id]] <- RunPCA(seurat_list_feature_count_filtered_mt_filtered[[sample_id]], features = VariableFeatures(object = seurat_list_feature_count_filtered_mt_filtered[[sample_id]]))
  seurat_list_feature_count_filtered_mt_filtered[[sample_id]] <- FindNeighbors(seurat_list_feature_count_filtered_mt_filtered[[sample_id]], dims = 1:15)
  seurat_list_feature_count_filtered_mt_filtered[[sample_id]] <- FindClusters(seurat_list_feature_count_filtered_mt_filtered[[sample_id]], resolution = 0.5)
  seurat_list_feature_count_filtered_mt_filtered[[sample_id]] <- RunUMAP(seurat_list_feature_count_filtered_mt_filtered[[sample_id]], dims = 1:15)
}

# Plot UMAP for each sample
for (sample_id in names(seurat_list_feature_count_filtered_mt_filtered)) {
  cat("Plotting UMAP for", sample_id, "\n")
  pdf(file = paste0("102_rm_low_quality_cluster_each_sample/102_rm_low_quality_cluster_each_sample_umap_low_quality_cells_removed_pipeline_rerun_w_cc_regressed_", sample_id, ".pdf"), 
      width = 8, height = 8)
  print(DimPlot(seurat_list_feature_count_filtered_mt_filtered[[sample_id]], reduction = "umap"))
  dev.off()
}

# Save the seurat object
saveRDS(seurat_list_feature_count_filtered_mt_filtered, file = "102_rm_low_quality_cluster_each_sample/102_rm_low_quality_cluster_each_sample_seu_obj_low_qual_cells_removed_pipeline_rerun_w_cc_regressed.RDS")

