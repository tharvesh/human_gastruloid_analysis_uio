# Integration of All Conditions - Server Execution Instructions

## Overview

This directory contains scripts to integrate all experimental conditions (condition_2_1, condition_3_1, and condition_3_2) while excluding day 2 samples (CHIR, TNKSi, UT, and RACL).

## Files Created

1. **107_integrate_all_conditions.R** - Main R script for integration analysis
2. **run_107_on_server.sh** - Slurm submission script for HPC cluster
3. **107_README_server_instructions.md** - This file

## What the Integration Script Does

The script performs the following steps:

1. Loads processed data from step 103 (after doublet removal)
2. Selects all samples from conditions 2_1, 3_1, and 3_2
3. Normalizes and identifies variable features for each sample
4. Selects 5,000 integration features across all samples
5. Performs reciprocal PCA (rPCA) integration
6. Runs standard Seurat pipeline (clustering, UMAP, etc.)
7. Finds marker genes for each cluster
8. Generates comprehensive QC plots and summaries

## Memory and Runtime Requirements

**Expected Resource Usage:**
- **Memory:** 64-128 GB RAM (depending on total cell count)
- **CPUs:** 8-16 cores recommended
- **Runtime:** 4-12 hours (depending on dataset size)
- **Disk Space:** ~5-10 GB for output files

## Instructions for Running on Server

### Step 1: Transfer Files to Server

```bash
# From your local machine
scp 107_integrate_all_conditions.R username@server:/path/to/project/
scp run_107_on_server.sh username@server:/path/to/project/
```

Alternatively, if using rsync:
```bash
rsync -avz --progress 107_integrate_all_conditions.R username@server:/path/to/project/
rsync -avz --progress run_107_on_server.sh username@server:/path/to/project/
```

### Step 2: Transfer Required Data Files

Make sure the following data file exists on the server:
```bash
103_doublet_calls_qc_and_rm/103_seurat_list_high_conf_doublets_removed_pipeline_rerun_w_cc_regressed.RDS
```

### Step 3: Edit the Submission Script

Before submitting, edit `run_107_on_server.sh` to customize:

```bash
nano run_107_on_server.sh
```

**Required changes:**
- Line 3: `#SBATCH --account=YOUR_ACCOUNT_NAME` - Replace with your project/account name
- Line 18: `#SBATCH --mail-user=YOUR_EMAIL@domain.com` - Replace with your email
- Line 29: `module load R/4.3.0` - Adjust R version to match your cluster

**Optional adjustments:**
- Line 4: `#SBATCH --time=24:00:00` - Adjust max runtime if needed
- Line 5: `#SBATCH --mem=128G` - Adjust memory allocation (use at least 64G)
- Line 6: `#SBATCH --cpus-per-task=16` - Adjust number of CPUs

### Step 4: Make Script Executable

```bash
chmod +x run_107_on_server.sh
```

### Step 5: Submit the Job

```bash
sbatch run_107_on_server.sh
```

### Step 6: Monitor the Job

Check job status:
```bash
squeue -u $USER
```

View output in real-time:
```bash
tail -f 107_integrate_all_*.out
```

Check for errors:
```bash
tail -f 107_integrate_all_*.err
```

### Step 7: Cancel Job (if needed)

```bash
scancel JOBID
```

## Alternative: Running Interactively on Server

If you prefer to run interactively (for debugging):

```bash
# Request interactive session
srun --account=YOUR_ACCOUNT --mem=128G --cpus-per-task=16 --time=12:00:00 --pty bash

# Load R module
module load R/4.3.0

# Run script
Rscript 107_integrate_all_conditions.R
```

## Expected Output Files

The script will create a directory `107_integrate_all_conditions/` containing:

### RDS Files (Seurat Objects)
- `107_integration_anchors.RDS` - Integration anchors (intermediate)
- `107_seurat_integrated_intermediate.RDS` - Integrated object before downstream analysis
- `107_seurat_integrated_all_conditions_complete.RDS` - Final integrated object

### CSV Files (Summaries and Markers)
- `107_integration_summary.csv` - Overall integration statistics
- `107_cells_per_condition.csv` - Cell counts by condition
- `107_cells_per_sample.csv` - Cell counts by sample
- `107_integrated_all_markers.csv` - All marker genes for each cluster
- `107_integrated_top5_markers.csv` - Top 5 markers per cluster
- `107_integrated_top10_markers.csv` - Top 10 markers per cluster

### PDF Files (Visualizations)
- `107_integrated_umap_plots.pdf` - UMAP visualizations (clusters, samples, conditions, day)
- `107_integrated_feature_plots.pdf` - Feature plots for QC metrics
- `107_integrated_violin_plots_by_condition.pdf` - QC metrics by condition
- `107_integrated_violin_plots_by_sample.pdf` - QC metrics by sample
- `107_integrated_pca_plots.pdf` - PCA visualizations
- `107_integrated_elbow_plot.pdf` - PCA elbow plot
- `107_integrated_top_variable_features.pdf` - Top variable features
- `107_integrated_dotplot_top_markers.pdf` - DotPlot of top 5 markers per cluster
- `107_integrated_dotplot_top3_markers.pdf` - DotPlot of top 3 markers per cluster

## Downloading Results from Server

After completion, download results to your local machine:

```bash
# Download entire output directory
scp -r username@server:/path/to/project/107_integrate_all_conditions/ ./

# Or use rsync (recommended)
rsync -avz --progress username@server:/path/to/project/107_integrate_all_conditions/ ./107_integrate_all_conditions/
```

## Troubleshooting

### Common Issues:

**1. Out of Memory Error**
- Increase memory allocation in submission script: `#SBATCH --mem=256G`
- Consider using fewer integration features (change line 82 in R script)

**2. Module Not Found**
- Check available R modules: `module avail R`
- Update module load command to match available version

**3. Job Fails Immediately**
- Check error log: `cat 107_integrate_all_*.err`
- Verify input file exists: `ls -lh 103_doublet_calls_qc_and_rm/103_seurat_list_high_conf_doublets_removed_pipeline_rerun_w_cc_regressed.RDS`

**4. Timeout Error**
- Increase time limit in submission script: `#SBATCH --time=48:00:00`

**5. R Package Missing**
- Install required packages on server:
```R
# Start R on server
R

# Install packages
install.packages(c("dplyr", "patchwork", "ggplot2", "here"))
if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")
BiocManager::install("Seurat")
BiocManager::install("dittoSeq")
```

## Cluster-Specific Notes

### For PBS/Torque Systems

Replace the Slurm directives with PBS equivalents:
```bash
#!/bin/bash
#PBS -N integrate_all_conditions
#PBS -A YOUR_ACCOUNT_NAME
#PBS -l walltime=24:00:00
#PBS -l mem=128gb
#PBS -l ncpus=16
#PBS -M YOUR_EMAIL@domain.com
#PBS -m abe

cd $PBS_O_WORKDIR
module load R/4.3.0
Rscript 107_integrate_all_conditions.R
```

### For SGE Systems

Replace with SGE directives:
```bash
#!/bin/bash
#$ -N integrate_all_conditions
#$ -P YOUR_PROJECT
#$ -l h_rt=24:00:00
#$ -l h_vmem=128G
#$ -pe smp 16
#$ -M YOUR_EMAIL@domain.com
#$ -m be

module load R/4.3.0
Rscript 107_integrate_all_conditions.R
```

## Additional Tips

1. **Test with subset**: For initial testing, consider creating a smaller subset of data
2. **Monitor memory usage**: Use `sacct -j JOBID --format=JobID,MaxRSS,Elapsed` after completion
3. **Save intermediate objects**: The script saves intermediate results to allow resuming if needed
4. **Checkpoint files**: Integration anchors are saved separately in case integration step fails

## Contact

For questions about the analysis, check the main README.md or contact your bioinformatics support team.

## Next Steps

After integration completes successfully:
1. Download and examine the UMAP plots to verify integration quality
2. Review marker genes to identify cell types
3. Compare integrated vs. non-integrated UMAPs
4. Proceed with downstream analyses (label transfer, differential expression, etc.)


