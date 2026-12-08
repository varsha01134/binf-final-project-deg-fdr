#!/bin/bash
#SBATCH --job-name=fig2
#SBATCH --partition=short
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=12:00:00
#SBATCH --output=logs/fig2_%A_%a.out
# Run from the repo root:
#   Fig 2A: sbatch --array=1-50 scripts/fig2_run.sbatch 0
#   Fig 2B: for n in 2 3 4 5 6 8 10 15 20 40 60 100; do sbatch --array=1-10 scripts/fig2_run.sbatch $n; done
module load miniconda3
eval "$(conda shell.bash hook)"
conda activate degfdr
cd "$SLURM_SUBMIT_DIR"
Rscript scripts/fig2_02_run_one.R "${SLURM_ARRAY_TASK_ID}" "${1:-0}"
