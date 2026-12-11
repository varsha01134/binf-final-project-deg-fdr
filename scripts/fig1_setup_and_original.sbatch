#!/bin/bash
#SBATCH --job-name=fig1_setup
#SBATCH --partition=short
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --output=/scratch/%u/degfdr/logs/fig1_setup_%j.out
set -eo pipefail

module load anaconda3/2024.06
source "$(conda info --base)/etc/profile.d/conda.sh"
export CONDA_PKGS_DIRS=/scratch/$USER/conda/pkgs

REPO=/scratch/$USER/degfdr/binf-final-project-deg-fdr
D=/scratch/$USER/degfdr/zenodo_v6/immuno
S=/scratch/raghavendra.v/deg_fdr_project/reference/authors_code/scripts
M=$D/GSE91061_BMS038109Sample.hg19.gene_readCount.tsv
C=$D/GSE91061_BMS038109Sample.conditions.tsv
cd $REPO

echo "== 1. Conda env =="
if conda activate degfdr 2>/dev/null && Rscript -e 'suppressMessages({library(DESeq2);library(edgeR)})'; then
  echo "degfdr env OK"
else
  echo "Env missing or broken (interrupted build) - rebuilding"
  conda deactivate 2>/dev/null || true
  conda env remove -y -n degfdr || true
  conda env create -f environment.yml
  conda activate degfdr
fi

echo "== 2. Extra packages =="
if ! Rscript -e 'suppressMessages({library(matrixTests);library(vcd);library(clusterProfiler);library(org.Hs.eg.db)})'; then
  conda install -y -c conda-forge -c bioconda r-matrixtests r-vcd bioconductor-clusterprofiler bioconductor-org.hs.eg.db
fi

echo "== 3. Label order check (should be 0) =="
paste <(head -1 $M | tr '\t' '\n' | tail -n +2 | tr -d '"' | cut -d_ -f2) \
      <(tr '\t' '\n' < $C) | awk '$1!=$2' | wc -l

echo "== 4. Original-data DEGs =="
mkdir -p results/fig1/original
for s in d e w; do
  echo "--- method $s started $(date)"
  Rscript $S/DEGs.R -g=$M -c=$C -s=$s -o=results/fig1/original/real.$s.tsv
done

echo "== 5. DEG counts (lines minus 1 header; target DESeq2=144, edgeR=319) =="
wc -l results/fig1/original/*.tsv
echo "DONE $(date)"
