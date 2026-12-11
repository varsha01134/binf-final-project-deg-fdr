#!/bin/bash
#SBATCH --job-name=fig1_perm
#SBATCH --partition=short
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --array=1-50
#SBATCH --output=/scratch/%u/degfdr/logs/fig1_perm_%A_%a.out
set -eo pipefail
module load anaconda3/2024.06
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate degfdr

REPO=/scratch/$USER/degfdr/binf-final-project-deg-fdr
D=/scratch/$USER/degfdr/zenodo_v6/immuno
M=$D/GSE91061_BMS038109Sample.hg19.gene_readCount.tsv
P=$D/GSE91061_BMS038109Sample.permutedConditionLabel.1000.tsv
OUT=$REPO/results/fig1/permutations
mkdir -p $OUT
cd $REPO

PER_TASK=20
START=$(( (SLURM_ARRAY_TASK_ID - 1) * PER_TASK + 1 ))
END=$(( START + PER_TASK - 1 ))

for i in $(seq $START $END); do
  id=$(printf "%04d" $i)
  cond=$(mktemp)
  sed -n "${i}p" $P > $cond
  for s in d e w; do
    f=$OUT/perm_${id}.$s.tsv
    [ -s "$f" ] && continue
    Rscript scripts/DEGs.R -g=$M -c=$cond -s=$s -o=$f.tmp
    mv $f.tmp $f
  done
  rm -f $cond
  echo "perm $id done $(date)"
done
