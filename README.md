# Human Dataset Igor – Single-Cell RNA-seq Analysis

This repository contains the end-to-end workflows used to process, quality-control, integrate, and analyse human single-cell RNA-seq data (Igor cohort). The project is organized as numbered stages with reusable scripts, supporting notebooks, and documentation for running on personal machines or HPC environments.

## Quick Orientation

- `data/ScRNAseq/` – raw 10x Genomics `.h5` matrices, Loupe exports, and sample metadata required for the pipeline.
- `01_prelim.Rmd`→`04_sample_by_sample_analysis.Rmd` – exploratory notebooks that informed the scripted workflows.
- `101_*`→`107_*` – primary QC and integration steps (per-sample filtering through full multi-condition integration).
- `201_*`→`401*` – day-wise integration, label transfer, PCA, enrichment, pseudobulk, and visualization utilities.
- `convert_to_loupe.R`, `999_create_cloupe_from_Seurat.R` – Loupe Browser export helpers.
- `107_QUICK_START.md`, `107_README_server_instructions.md` – how to launch the full integration on an HPC cluster (`run_107_on_server.sh`).
- `human_dataset_igor.Rproj` – RStudio project file pointing at the repository root.

## Software & Data Requirements

- R ≥ 4.3 (scripts reference cluster modules using 4.3.0).
- Core packages: `Seurat`, `dplyr`, `patchwork`, `ggplot2`, `dittoSeq`, `here`, `scDblFinder`, `SingleCellExperiment`, `clusterProfiler`, `org.Hs.eg.db`, `enrichplot`, `sumoscrnaseq`, `loupeR`, `scuttle`, `DESeq2`, `tidyr`, `gprofiler2`, `cowplot`, `ggrepel`, `RColorBrewer`, `pheatmap`, `scater`.
- All scripts assume execution from the project root so relative paths resolve 
- Input matrices and metadata live under `data/ScRNAseq/individual_raw_counts/` and `data/ScRNAseq/aggregated/`; keep directory names unchanged or adjust path variables at the top of each script.

## Recommended Execution Order

### Exploratory Notebooks
- `01_prelim.Rmd`, `02_prelim_single_samples.Rmd`, `03_prelim_from_merged.Rmd`, `04_sample_by_sample_analysis.Rmd` document early decisions; reopen in RStudio when adapting thresholds or visual styles.

### Stage 100 – Per-sample QC & Cleaning
- `sample_analysis_script.R` – loads each `.h5`, attaches metadata, performs basic filtering, and generates QC plots under `output/`.
- `101_QC.R` – reproduces initial QC with reproducible thresholds, writing filtered counts, mitochondrial summaries, and `101_seurat_list_feature_count_filtered_mt_filtered.RDS`.
- `102_rm_low_quality_cluster_each_sample.R` – generates per-sample diagnostics (violins, feature scatter, UMAPs), regresses cell-cycle effects, and saves refined objects to `102_rm_low_quality_cluster_each_sample/`.
- `103_doublet_calls_qc_and_rm.R` – applies `scDblFinder`, produces doublet statistics and visualizations, and saves high-confidence singlets in `103_doublet_calls_qc_and_rm/`.

### Stage 104–107 – Condition-Level Integration
- `104_merge_by_condition_and_pipeline.R` – merges filtered singlets by condition, runs clustering/marker discovery, and emits PDFs/CSVs under `104_merge_by_condition_and_pipeline/`.
- `105_integrate_samples_within_conditions.R` – performs rPCA integration per condition, tracking integration stats and saving intermediate/final Seurat objects in `105_integrate_samples_within_conditions/`.
- `106_transfer_labels_lanner.R` – transfers Lanner reference labels onto condition-level integrations, producing comparison plots in `106_transfer_labels_lanner/`.
- `107_integrate_all_conditions.R` – combines all condition-specific objects, re-clusters, finds markers, and exports comprehensive summaries to `107_integrate_all_conditions/`. Use `run_107_on_server.sh` for Slurm submissions; see `107_QUICK_START.md` and `107_README_server_instructions.md` for step-by-step HPC guidance (resource recommendations, troubleshooting, rsync commands).

### Stage 200–300 – Day-Wise Integration & Label Transfer
- `201_integrate_samples_by_day.R` – re-integrates samples grouped by experimental day, mirroring the 100-level workflow; outputs in `201_integrate_samples_by_day/`.
- `202_transfer_labels_lanner_by_day.R` – label transfer for day-based integrations (`202_transfer_labels_lanner_by_day/`).
- `301_transfer_labels_2d_samples.R` and the accompanying `301_transfer_labels_2d_samples/` directory – label transfer focusing on 2D data subsets; `301_label_transfer_summary.txt` captures high-level results.
- `301_2d_samples_pseudobulk.R` – builds pseudobulk matrices from 2D label-transferred objects, performs DESeq2 differential expression analysis across condition pairs, and writes results to `301_2d_samples_pseudobulk/` (CSVs, DESeq2 objects, enrichment outputs).
- `301_2d_samples_pseudobulk_analysis.R` – comprehensive downstream analysis of 2D pseudobulk results: generates volcano plots, heatmaps, PCA visualizations, and GO enrichment analysis (via gprofiler2) for upregulated genes; outputs combined PCA across all conditions in `301_2d_samples_pseudobulk/pca_combined/`.

### Stage 400 – Downstream Summaries & Pseudobulk
- `401_create_combined_pca.R` and `401_pca_combined/` – aggregated PCA diagnostics across integrations.
- `401_simple_visualizations.R` – quick plotting utilities for integrated objects.
- `401_pseudobulk_minimal.R` & `401_pseudobulk_results/` – builds pseudobulk matrices and differential outputs.
- `401_enrichment_analysis.R` – enrichment on pseudobulk or cluster markers.
- `401A_pseudobulk_minimal_only_120hr.R` with outputs under `401A_pseudobulk_results_condition_3_1_vs_3_2_day5/` for targeted contrasts.

### Utilities & Conversions
- `convert_to_loupe.R` and `999_create_cloupe_from_Seurat.R` – convert Seurat objects (`*.RDS`) into Loupe Browser `.cloupe` files (default output folder inferred from arguments).
- `sumoscrnaseq_batch_process.R` – wraps `sumoscrnaseq` automation across Seurat objects.
- `remove_clusters_and_reprocess.R`, `run_doublet_detection.R`, `is_it_low_quality_cells.R`, `analyse_cluster.R` – ad hoc scripts for pruning clusters, re-running QC, and drilling into cluster phenotypes.
- `301_transfer_labels_2d_samples/merge_and_convert_to_loupe.R` – helper for merging 2D label transfer results and exporting Loupe files.
- `999_pseudobulk_try.r`, `psd.R3.6.em.seurat.ob.rds`, `prelim_merged.R` – historical experiments retained for reference.

## Output Conventions

- Stage-specific directories (`101_QC/`, `104_merge_by_condition_and_pipeline/`, etc.) mirror script numbers; each contains PDFs, CSVs, and RDS checkpoints for that stage.
- Expect large intermediate objects: clean up (`rm`) after downstream analyses to save space (see tips in `107_QUICK_START.md`).
- Loupe exports default to `converted.cloupe`; scripts automatically rename using the originating sample.
- When re-running steps, delete or move old outputs to avoid mixing artifacts from different parameter sets.

## Running on HPC

- Use `run_107_on_server.sh` for Slurm clusters; edit account, email, module versions, and resource blocks before submission (`chmod +x` then `sbatch`).
- The quick-start/server READMEs include alternative commands (interactive `srun`, log monitoring, rsync download) and troubleshooting checklists (memory, timeout, missing modules).
- Validate that `103_doublet_calls_qc_and_rm/103_seurat_list_high_conf_doublets_removed_pipeline_rerun_w_cc_regressed.RDS` is present before launching integration jobs.

## Tips for Extending the Pipeline

- All scripts assume Seurat v5-compatible objects; if upgrading, verify `SeuratObject::JoinLayers()` usage.
- Customize thresholds (e.g., mitochondrial cut-offs, integration features) at the top of each script and document deviations in version control.
- For new conditions or timepoints, replicate the numbered directory structure to keep provenance clear.
- Track package versions (e.g., `sessionInfo()`) when publishing results to ensure reproducibility.

## Additional Documentation

- `107_QUICK_START.md` – condensed run sheet for the full integration.
- `107_README_server_instructions.md` – detailed HPC instructions (Slurm-focused, adaptable to other schedulers).
- PDFs inside the numbered output folders illustrate expected figures for QC, integration, and pseudobulk differential analyses.

Last updated: 2025-11-17