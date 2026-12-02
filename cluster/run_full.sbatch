#!/bin/bash
# Full run of the PD 11-dataset pipeline (all ~1.5 M nuclei) on Cayuga.
# Submit from the project folder:   sbatch cluster/run_full.sbatch          (all steps 03-08)
#                                   sbatch cluster/run_full.sbatch 05       (resume from step 05)
#SBATCH --job-name=pd11_full
#SBATCH --partition=scu-cpu
#SBATCH --cpus-per-task=16
#SBATCH --mem=600G
#SBATCH --time=3-00:00:00            # check the partition limit with: sinfo -p scu-cpu -o "%P %l"
#SBATCH --output=logs/pd11_full_%j.out
#SBATCH --error=logs/pd11_full_%j.err
set -euo pipefail
mkdir -p logs
# --- software: EITHER the cluster R module OR the conda env from setup_env.sh (comment out the other) ---
# module load R/4.4                  # check the exact name with: module avail R
source "$HOME/miniforge3/etc/profile.d/conda.sh" && conda activate pd11
export PD_RUN=full                   # R/utils.R switches to: all nuclei, sketch integration, BPCells
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
echo "start $(date)  node $(hostname)  from step ${1:-03}"
Rscript R/run_all.R "${1:-3}"
echo "done $(date)"
