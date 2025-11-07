library(mousescrnaseq)
library(Seurat)
library(tidyverse)


# load data
data <- readRDS("data/ScRNAseq/individual_raw_counts/merged_seurat_untouched.rds")

# Calculate the percentage of mitochondrial genes
data[["percent.mt"]] <- PercentageFeatureSet(data, pattern = "^MT-")

# Visualize the percentage of mitochondrial genes
VlnPlot(data, features = "percent.mt", pt.size = 0)