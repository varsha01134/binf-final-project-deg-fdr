#!/bin/bash
#SBATCH --job-name=fig2_true
#SBATCH --partition=short
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=12:00:00
#SBATCH --output=logs/fig2_truedegs_%j.out
# Run from the repo root: sbatch scripts/fig2_truedegs.sbatch
module load miniconda3
eval "$(conda shell.bash hook)"
conda activate degfdr
cd "$SLURM_SUBMIT_DIR"
Rscript scripts/fig2_01_define_true_degs.R
