# Quick Start Guide - Integration of All Conditions

## What Was Created

I've created a complete integration analysis that combines all your day 3 samples (conditions 2_1, 3_1, and 3_2) while excluding the day 2 samples (CHIR, TNKSi, UT, RACL).

## Files Created

| File | Purpose |
|------|---------|
| `107_integrate_all_conditions.R` | Main R analysis script |
| `run_107_on_server.sh` | Slurm submission script |
| `run_107_on_server_PBS.sh` | PBS/Torque submission script |
| `run_107_on_server_SGE.sh` | SGE/UGE submission script |
| `107_README_server_instructions.md` | Detailed documentation |
| `107_QUICK_START.md` | This quick reference |

## Which Submission Script Should I Use?

### Check Your Cluster Type

Run this command on your server:
```bash
# Check for Slurm
which sbatch
# If found → Use run_107_on_server.sh

# Check for PBS/Torque
which qsub
# If found → Use run_107_on_server_PBS.sh or run_107_on_server_SGE.sh
```

### Quick Command Reference

| Cluster System | Submit Job | Check Status | Cancel Job |
|----------------|------------|--------------|------------|
| **Slurm** | `sbatch run_107_on_server.sh` | `squeue -u $USER` | `scancel JOBID` |
| **PBS** | `qsub run_107_on_server_PBS.sh` | `qstat -u $USER` | `qdel JOBID` |
| **SGE** | `qsub run_107_on_server_SGE.sh` | `qstat -u $USER` | `qdel JOBID` |

## 5-Step Execution Guide

### 1. Transfer Files to Server

```bash
# From your local machine
scp 107_integrate_all_conditions.R username@server:/path/to/project/
scp run_107_on_server.sh username@server:/path/to/project/  # Choose appropriate script
```

### 2. Edit Submission Script

Replace these lines:
- `YOUR_ACCOUNT_NAME` → Your project/account ID
- `YOUR_EMAIL@domain.com` → Your email address
- `R/4.3.0` → Available R version on your cluster

```bash
# On server
nano run_107_on_server.sh
```

### 3. Make Executable and Submit

```bash
chmod +x run_107_on_server.sh
sbatch run_107_on_server.sh  # or qsub for PBS/SGE
```

### 4. Monitor Progress

```bash
# Check job status
squeue -u $USER  # or qstat -u $USER

# Watch output
tail -f 107_integrate_all_*.out
```

### 5. Download Results

```bash
# From your local machine
rsync -avz username@server:/path/to/project/107_integrate_all_conditions/ ./
```

## What Samples Are Being Integrated?

### Included (12 samples total):
- **Condition 2_1:** 2_2_1, 3_2_1, 4_2_1, 5_2_1
- **Condition 3_1:** 2_3_1, 3_3_1, 4_3_1, 5_3_1
- **Condition 3_2:** 2_3_2, 3_3_2, 4_3_2, 5_3_2

### Excluded (day 2 samples):
- CHIR
- TNKSi
- UT
- RACL

## Expected Resource Usage

| Resource | Recommended | Minimum |
|----------|-------------|---------|
| **Memory** | 128 GB | 64 GB |
| **CPUs** | 16 cores | 8 cores |
| **Time** | 24 hours | 12 hours |
| **Disk** | 10 GB | 5 GB |

## Expected Runtime

- **Small dataset** (<50k cells): 2-4 hours
- **Medium dataset** (50-200k cells): 4-8 hours  
- **Large dataset** (>200k cells): 8-12+ hours

## Output Files You'll Get

### Key Files to Check First:
1. **107_integrated_umap_plots.pdf** - Visual overview of integration
2. **107_integration_summary.csv** - Statistics summary
3. **107_integrated_top5_markers.csv** - Cluster markers
4. **107_seurat_integrated_all_conditions_complete.RDS** - Final object for downstream analysis

### All Output Files:

**Seurat Objects (.RDS):**
- Integration anchors (intermediate checkpoint)
- Integrated object (intermediate)
- Final complete object

**Summaries (.CSV):**
- Integration statistics
- Cells per condition
- Cells per sample
- All marker genes
- Top 5 markers per cluster
- Top 10 markers per cluster

**Visualizations (.PDF):**
- UMAP plots (clusters, samples, conditions, days)
- Feature plots (QC metrics)
- Violin plots (by condition and sample)
- PCA plots
- Elbow plot
- Top variable features
- DotPlot of top 5 markers per cluster
- DotPlot of top 3 markers per cluster

## Troubleshooting One-Liners

```bash
# Check if job is running
squeue -u $USER | grep integrate

# View last 50 lines of output
tail -50 107_integrate_all_*.out

# Check for errors
grep -i error 107_integrate_all_*.err

# Check memory usage after job completes
sacct -j JOBID --format=JobID,MaxRSS,Elapsed

# Free up space by removing intermediate files (after confirming completion)
rm 107_integrate_all_conditions/107_integration_anchors.RDS
rm 107_integrate_all_conditions/107_seurat_integrated_intermediate.RDS
```

## Marker Visualization

The script creates **DotPlot** visualizations for marker genes instead of heatmaps:
- DotPlot shows both expression level (color) and percentage of cells expressing (size)
- Easier to interpret across many clusters
- No scaling issues
- Creates both top 5 and top 3 marker versions for flexibility

## Common Adjustments

### If you run out of memory:
```bash
# In submission script, change:
#SBATCH --mem=256G
```

### If job times out:
```bash
# In submission script, change:
#SBATCH --time=48:00:00
```

### If you need faster processing:
```bash
# In submission script, change:
#SBATCH --cpus-per-task=32
```

### To reduce memory usage:
```bash
# In 107_integrate_all_conditions.R, line 82, change:
integration_features <- SelectIntegrationFeatures(object.list = seurat_objects_all, nfeatures = 3000)
# (reduced from 5000 to 3000)
```

## Next Steps After Completion

1. Download and examine UMAP plots
2. Check integration summary statistics
3. Review top marker genes for each cluster
4. Perform label transfer (similar to step 106 or 202)
5. Run differential expression analysis
6. Create publication-quality figures

## Need Help?

- **Full documentation:** See `107_README_server_instructions.md`
- **Server-specific help:** Contact your HPC support team
- **R/Seurat help:** Check Seurat documentation or vignettes

## Running Locally (Not Recommended)

If you absolutely must run locally:
```bash
# Warning: This may freeze your laptop!
cd /path/to/project
Rscript 107_integrate_all_conditions.R
```

**Note:** This is NOT recommended as it will likely:
- Use all your RAM
- Take 12-24+ hours
- Make your computer unusable during processing
- May crash due to memory limitations

Use the server submission scripts instead!


