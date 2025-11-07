# Single-Cell RNA-seq Analysis Pipeline

This project provides a complete workflow for processing, quality control, visualization, and advanced filtering of single-cell RNA-seq data using Seurat and the custom `sumoscrnaseq` package.

## Prerequisites

- R (≥ 4.0)
- R packages: `Seurat`, `ggplot2`, `patchwork`, `sumoscrnaseq`, `loupeR`, and others as required by each script
- Bioconductor packages: `clusterProfiler`, `org.Hs.eg.db`, `enrichplot` (for cluster analysis)
- All scripts are run from the project root directory

### Installing Required Packages

**CRAN packages:**
```r
install.packages(c("Seurat", "ggplot2", "patchwork", "loupeR"))
```

**Bioconductor packages (for cluster analysis):**
```r
# Install BiocManager if not already installed
if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")

# Install Bioconductor packages
BiocManager::install(c("clusterProfiler", "org.Hs.eg.db", "enrichplot"))
```

---

## 1. sample_analysis_script.R

**Purpose:**  
Processes individual samples from raw h5 files to Seurat objects, applies quality filters, and saves processed objects.

**How to run:**
```bash
Rscript sample_analysis_script.R
```

**Outputs:**  
- Processed Seurat objects: `output/processed_samples/processed_[sample].rds`

---

## 2. analyze_distributions.R

**Purpose:**  
Analyzes RNA count distributions from processed Seurat objects, generates summary statistics, and creates density/histogram plots.

**How to run:**
```bash
Rscript analyze_distributions.R
```

**Outputs:**  
- Distribution plots: `output/distribution_hist_[sample].png`, `output/distribution_density_[sample].png`
- Summary HTML report: `output/distribution_hist_summary_output.html`
- Summary CSV: `output/distribution_summary_data.csv`

---

## 3. analyze_qc_plots.R

**Purpose:**  
Analyzes QC plot PDFs and generates HTML summary reports with cluster-level statistics and quality metrics.

**How to run:**
```bash
Rscript analyze_qc_plots.R
```

**Outputs:**  
- QC analysis HTML report: `output/qc_analysis_summary.html`
- Per-sample QC reports and summary CSVs

---

## 4. create_umap_plots.R

**Purpose:**  
Generates UMAP visualizations for each sample, coloring by features such as nCount_RNA, nFeature_RNA, S.Score, G2M.Score, Phase, and seurat_clusters.

**How to run:**
```bash
Rscript create_umap_plots.R
```

**Outputs:**  
- Individual UMAP plots: `output/umap_plots/[sample]/umap_[sample]_[feature].png`
- Combined UMAP plot: `output/umap_plots/[sample]/umap_combined_[sample].png`

---

## 5. sumoscrnaseq_batch_process.R

**Purpose:**  
Processes all Seurat objects using the `sumoscrnaseq` package, applies QC, and saves results.

**How to run:**
```bash
Rscript sumoscrnaseq_batch_process.R
```

**Outputs:**  
- QC plots: `output/sumoscrnaseq_qc_plots/qc_[sample].pdf`
- Processed objects: `output/processed_samples/processed_[sample].rds`

---

## 6. remove_clusters_and_reprocess.R

**Purpose:**  
Removes specified clusters from a Seurat object, reprocesses the data, and generates new QC and UMAP plots.

**How to run:**
```bash
Rscript remove_clusters_and_reprocess.R [sample_name] [clusters_to_remove]
```
**Example:**
```bash
Rscript remove_clusters_and_reprocess.R 1-2-1a_2-2-1 "4"
Rscript remove_clusters_and_reprocess.R 1-2-1a_2-2-1 "0,1,2"
```

**Outputs:**  
- Filtered object: `output/filtered_samples/filtered_[sample]_removed_[clusters].rds`
- Processed filtered object: `output/filtered_samples/processed_filtered_[sample]_removed_[clusters].rds`
- QC plots: `output/filtered_qc_plots/qc_filtered_[sample]_removed_[clusters].pdf`
- UMAP plots: `output/filtered_umap_plots/[sample]_removed_[clusters]/umap_[sample]_[feature].png`
- Combined UMAP: `output/filtered_umap_plots/[sample]_removed_[clusters]/umap_combined_[sample].png`
- Summary report: `output/filtered_samples/summary_[sample]_removed_[clusters].txt`

---

## 7. run_doublet_detection.R

**Purpose:**  
Runs doublet detection using the `run_scdblfinder` function from sumoscrnaseq package on any Seurat RDS files, creates UMAP plots highlighting doublets, and generates a detailed HTML summary report.

**How to run:**
```bash
Rscript run_doublet_detection.R [input_directory] [output_directory]
```
**Example:**
```bash
Rscript run_doublet_detection.R output/processed_samples output/doublet_results
Rscript run_doublet_detection.R output/filtered_samples output/doublet_filtered_results
Rscript run_doublet_detection.R output/processed_samples output/doublet_analysis
```

**Outputs:**  
- Processed objects with doublet info: `[output_dir]/doublet_detection/processed_with_doublets_[sample].rds`
- Metadata with doublet classification: `[output_dir]/doublet_metadata/metadata_doublets_[sample].csv`
- UMAP plots: `[output_dir]/doublet_umap_plots/[sample]/umap_doublet_[sample].png`
- HTML summary report: `[output_dir]/doublet_detection/doublet_detection_summary.html`
- Summary CSV: `[output_dir]/doublet_detection/doublet_detection_summary.csv`

---

## 8. convert_to_loupe.R

**Purpose:**  
Converts RDS files containing Seurat objects to Loupe files (.cloupe) for visualization in 10x Genomics Loupe Browser.

**How to run:**
```bash
Rscript convert_to_loupe.R [input_folder] [output_folder]
```
**Example:**
```bash
Rscript convert_to_loupe.R output/processed_samples
Rscript convert_to_loupe.R output/processed_samples loupe_files
Rscript convert_to_loupe.R output/filtered_samples filtered_loupe_files
```

**Outputs:**  
- Loupe files: `[output_folder]/[sample_name].cloupe`

**Requirements:**
- `loupeR` package must be installed (`install.packages("loupeR")`)
- Seurat objects must have RNA assay and clustering information
- The script automatically handles the default `converted.cloupe` file created by loupeR and renames it appropriately

**Notes:**
- The loupeR package creates a temporary file named `converted.cloupe` which is automatically renamed to the sample-specific filename
- Each Loupe file will be named after the original RDS file (e.g., `processed_1-2-1a_2-2-1.cloupe`)

---

## 9. analyse_cluster.R

**Purpose:**  
Performs detailed analysis of specific clusters in Seurat objects, including marker gene identification, GO enrichment analysis, and signature scoring.

**How to run:**
```bash
Rscript analyse_cluster.R [sample_name] [cluster_id] [input_folder] [output_folder]
```
**Example:**
```bash
Rscript analyse_cluster.R 1-2-1a_2-2-1 0
Rscript analyse_cluster.R 1-2-1a_2-2-1 5
Rscript analyse_cluster.R 1-2-1a_2-2-1 9 output/processed_samples output/cluster_analysis
Rscript analyse_cluster.R --help
```

**Outputs:**  
- QC summary: `[output_folder]/[sample_name]/cluster_[cluster_id]_qc_summary.txt`
- QC UMAP plots: `[output_folder]/[sample_name]/cluster_[cluster_id]_qc_umap.png`
- Marker genes: `[output_folder]/[sample_name]/cluster_[cluster_id]_top_markers.csv`
- Heatmap: `[output_folder]/[sample_name]/cluster_[cluster_id]_heatmap.png`
- Dot plot: `[output_folder]/[sample_name]/cluster_[cluster_id]_dotplot.png`
- GO enrichment: `[output_folder]/[sample_name]/cluster_[cluster_id]_go_enrichment.csv`
- GO plot: `[output_folder]/[sample_name]/cluster_[cluster_id]_go_enrichment.png`

**Requirements:**
- `clusterProfiler`, `org.Hs.eg.db`, `enrichplot` packages must be installed
- Seurat objects must have clustering information
- **Cluster ID is required** - the script will show available clusters if not specified
- Default values: sample="1-2-1a_2-2-1", input_folder="output/processed_samples", output_folder="output/cluster_analysis"

---

## 10. is_it_low_quality_cells.R

**Purpose:**  
Probes specific clusters for low-quality cells using quality control genes, gene set scoring, and cluster-specific analysis.

**How to run:**
```bash
Rscript is_it_low_quality_cells.R [sample_name] [cluster_id] [input_folder] [output_folder]
```
**Example:**
```bash
Rscript is_it_low_quality_cells.R 1-2-1a_2-2-1 0
Rscript is_it_low_quality_cells.R 1-2-1a_2-2-1 5
Rscript is_it_low_quality_cells.R 1-2-1a_2-2-1 9 output/processed_samples output/cluster_quality_analysis
Rscript is_it_low_quality_cells.R --help
```

**Outputs:**  
- QC genes violin plot: `[output_folder]/[sample_name]/cluster_[cluster_id]_qc_genes_violin.png`
- Gene set scores feature plot: `[output_folder]/[sample_name]/cluster_[cluster_id]_gene_set_scores.png`
- Gene set scores violin plot: `[output_folder]/[sample_name]/cluster_[cluster_id]_gene_set_scores_violin.png`
- Cluster UMAP: `[output_folder]/[sample_name]/cluster_[cluster_id]_umap.png`
- Quality summary: `[output_folder]/[sample_name]/cluster_[cluster_id]_quality_summary.csv`

**Requirements:**
- Seurat objects must have clustering information
- **Cluster ID is required** - the script will show available clusters if not specified
- Default values: sample="1-2-1a_2-2-1", input_folder="output/processed_samples", output_folder="output/cluster_quality_analysis"

**Analysis includes:**
- Quality control genes (RPS3, RPL13, MT-CO1, FOS, JUN) violin plots
- Gene set scoring for pluripotent, mesoderm, endoderm, and ectoderm markers
- Cluster-specific PCA and UMAP analysis
- Quality metrics summary (cell counts, RNA counts, features, mitochondrial percentage)

---

## Output Directory Structure

```
output/
├── processed_samples/
├── filtered_samples/
├── filtered_qc_plots/
├── filtered_umap_plots/
├── umap_plots/
├── sumoscrnaseq_qc_plots/
├── cluster_analysis/
│   └── [sample_name]/
│       ├── cluster_[cluster_id]_qc_summary.txt
│       ├── cluster_[cluster_id]_qc_umap.png
│       ├── cluster_[cluster_id]_top_markers.csv
│       ├── cluster_[cluster_id]_heatmap.png
│       ├── cluster_[cluster_id]_dotplot.png
│       ├── cluster_[cluster_id]_go_enrichment.csv
│       └── cluster_[cluster_id]_go_enrichment.png
├── cluster_quality_analysis/
│   └── [sample_name]/
│       ├── cluster_[cluster_id]_qc_genes_violin.png
│       ├── cluster_[cluster_id]_gene_set_scores.png
│       ├── cluster_[cluster_id]_gene_set_scores_violin.png
│       ├── cluster_[cluster_id]_umap.png
│       └── cluster_[cluster_id]_quality_summary.csv
├── loupe_files/
├── distribution_hist_summary_output.html
├── distribution_summary_data.csv
├── qc_analysis_summary.html
├── qc_summary_all_samples.csv
└── [various individual plots and reports]

# Doublet detection results can be saved to any user-specified directory
# Example: output/doublet_results/, output/doublet_filtered_results/, etc.

# Loupe files can be saved to any user-specified directory
# Example: loupe_files/, filtered_loupe_files/, etc.
```

---

## Notes

- All scripts should be run from the project root.
- Make sure all required R packages are installed.
- Adjust script parameters as needed for your dataset and analysis goals.
- The loupeR package requires Seurat objects with proper clustering and dimensionality reduction (UMAP/tSNE) for optimal Loupe Browser visualization.
- Cluster analysis requires Seurat objects with clustering information and may take longer for large datasets.