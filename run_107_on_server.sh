#!/bin/bash
#SBATCH --job-name=integrate_all_conditions
#SBATCH --account=YOUR_ACCOUNT_NAME        # Replace with your account/project name
#SBATCH --time=24:00:00                    # Max 24 hours runtime
#SBATCH --mem=128G                         # Request 128GB RAM (adjust based on your data size)
#SBATCH --cpus-per-task=16                 # Request 16 CPU cores
#SBATCH --output=107_integrate_all_%j.out  # Standard output log
#SBATCH --error=107_integrate_all_%j.err   # Standard error log
#SBATCH --mail-type=END,FAIL               # Email notifications
#SBATCH --mail-user=YOUR_EMAIL@domain.com  # Replace with your email

# Print job information
echo "=========================================="
echo "Job ID: $SLURM_JOB_ID"
echo "Job Name: $SLURM_JOB_NAME"
echo "Node: $SLURM_NODELIST"
echo "Start Time: $(date)"
echo "Working Directory: $(pwd)"
echo "=========================================="
echo ""

# Load R module (adjust version as needed for your cluster)
# Example for different cluster systems:
module purge
module load R/4.3.0  # Adjust version as available on your system

# Alternative module loading commands for different systems:
# module load R/4.2.1
# module load gcc/11.2.0 R/4.3.1

# Print R version
echo "R version:"
R --version
echo ""

# Set number of threads for parallel operations
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
export MKL_NUM_THREADS=$SLURM_CPUS_PER_TASK

# Print memory information
echo "Memory allocated: $SLURM_MEM_PER_NODE MB"
echo "CPUs allocated: $SLURM_CPUS_PER_TASK"
echo ""

# Navigate to project directory (update path as needed)
cd $SLURM_SUBMIT_DIR
echo "Project directory: $(pwd)"
echo ""

# Create a timestamp for logging
TIMESTAMP=$(date +"%Y%m%d_%H%M%S")
echo "Starting integration analysis at: $TIMESTAMP"
echo ""

# Run the R script
echo "Running 107_integrate_all_conditions.R..."
echo "=========================================="
Rscript 107_integrate_all_conditions.R

# Check if R script completed successfully
if [ $? -eq 0 ]; then
    echo ""
    echo "=========================================="
    echo "Integration completed successfully!"
    echo "End Time: $(date)"
    echo "=========================================="
else
    echo ""
    echo "=========================================="
    echo "ERROR: Integration failed!"
    echo "End Time: $(date)"
    echo "Check error log for details: 107_integrate_all_${SLURM_JOB_ID}.err"
    echo "=========================================="
    exit 1
fi

# Print disk usage of output directory
echo ""
echo "Output directory size:"
du -sh 107_integrate_all_conditions/
echo ""

# List output files
echo "Output files created:"
ls -lh 107_integrate_all_conditions/
echo ""

echo "Job completed!"


