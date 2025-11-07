library(dplyr)
library(Seurat)
library(patchwork)
library(here)
library(ggplot2)

# Create output directory - 101_QC if it doesn't exist
if (!dir.exists("101_QC")) dir.create("101_QC")

h5_dir <- here("data/ScRNAseq/individual_raw_counts/")
h5_files <- list.files(h5_dir, pattern = "\\.h5$", full.names = TRUE)

#Read metadata
meta_path <- here("data/ScRNAseq/aggregated/aggregation.csv")
metadata <- readr::read_csv(meta_path)
metadata$molecule_h5 <- NULL
metadata$sample_name <- paste(metadata$library, metadata$batch, sep = "_")

seurat_list <- list()

for(file in h5_files)
{
  sample_name <- gsub(".h5$", "", basename(file))
  sample_id <- strsplit(sample_name, "_")[[1]][2]
  # Replace hyphen with underscore
  sample_id <- gsub("-", "_", sample_id)
  counts <- Read10X_h5(file)
  seurat_obj <- CreateSeuratObject(counts = counts, project = sample_id)
  seurat_list[[sample_id]] <- seurat_obj
}

cb_counts_start <- data.frame(
  sample = names(seurat_list),
  n_cb = sapply(seurat_list, function(obj) ncol(obj))
)
# Write to csv
write.csv(cb_counts_start, file = "101_QC/101_cb_counts_start.csv", row.names = F)

# Filter cells based on the common cutoff
min_features <- 200
max_features <- 7500
min_counts <- 400
max_counts <- 40000

seurat_list_feature_count_filtered <- lapply(seurat_list, function(obj) {
  obj <- subset(obj, subset = nFeature_RNA > min_features & 
                  nFeature_RNA <= max_features & 
                  nCount_RNA > min_counts &
                  nCount_RNA <= max_counts)
})

# Calculate mitochondrial percentage for each sample
for (sample_id in names(seurat_list_feature_count_filtered)) {
  seurat_list_feature_count_filtered[[sample_id]][["percent.mt"]] <- PercentageFeatureSet(seurat_list_feature_count_filtered[[sample_id]], pattern = "^MT-")
}

cb_counts_end <- data.frame(
  sample = names(seurat_list_feature_count_filtered),
  n_cb = sapply(seurat_list_feature_count_filtered, function(obj) ncol(obj))
)
colnames(cb_counts_end) <- c("sample", "n_cb_with_features_and_counts_filtered")
# Write to csv
write.csv(cb_counts_end, file = "101_QC/101_cb_counts_filtered.csv", row.names = F)

# Remove seurat_list
rm(seurat_list)
gc()

# Calculate mitochondrial percentage for each sample
avg_mt_df <- data.frame(
  sample = names(seurat_list_feature_count_filtered),
  avg_percent_mt = sapply(seurat_list_feature_count_filtered, function(obj) 
  {
    mean(obj$percent.mt)
  })
)

# Write to csv
write.csv(avg_mt_df, file = "101_QC/101_avg_mt_df_before_mt_filtering.csv", row.names = F)

# Apply mitochondrial percentage filtering - 40%
seurat_list_feature_count_filtered_mt_filtered <- lapply(seurat_list_feature_count_filtered, function(obj) {
  obj <- subset(obj, subset = percent.mt < 40)
})

# Calculate mitochondrial percentage for each sample
avg_mt_df_mt_filtered <- data.frame(
  sample = names(seurat_list_feature_count_filtered_mt_filtered),
  avg_percent_mt = sapply(seurat_list_feature_count_filtered_mt_filtered, function(obj) 
  {
    mean(obj$percent.mt)
  }),
  num_cells = sapply(seurat_list_feature_count_filtered_mt_filtered, function(obj) 
  {
    ncol(obj)
  })
)

# Write to csv
write.csv(avg_mt_df_mt_filtered, file = "101_QC/101_avg_mt_df_after_mt_filtering.csv", row.names = F)

# Write the seurat_list_feature_count_filtered_mt_filtered to RDS
saveRDS(seurat_list_feature_count_filtered_mt_filtered, file = "101_QC/101_seurat_list_feature_count_filtered_mt_filtered.RDS")

# Remove seurat_list_feature_count_filtered_mt_filtered
rm(seurat_list_feature_count_filtered_mt_filtered)
gc()
