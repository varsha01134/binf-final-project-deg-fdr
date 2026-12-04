
# Reproducing Li et al. (2022), Genome Biology 23:79



## Data (on Explorer cluster, not on GitHub)

Base: /scratch/raghavendra.v/deg_fdr_project/

- Fig 1 raw counts (GSE91061, 109 samples): data/raw/GSE91061_BMS038109Sample.hg19KnownGene.raw.csv.gz

- Fig 2 GTEx heart LV (432 samples): data/raw/gene_reads_2017-06-05_v8_heart_left_ventricle.gct.gz

- Fig 2 GTEx atrial appendage (429 samples): data/raw/gene_reads_2017-06-05_v8_heart_atrial_appendage.gct.gz

  NOTE: paper used 386 vs 372 samples -> check authors' filtering

- Authors' Zenodo files (incl. their 1000-permutation results): data/zenodo/

- Authors' GitHub code: reference/authors_code/



## Environment

conda env create -f environment.yml && conda activate degfdr

Package versions: /scratch/raghavendra.v/deg_fdr_project/sessionInfo.txt

Paper used R 4.0.2, DESeq2 1.28.1, edgeR 3.30.3



## Who does what

- Keegan: Fig 1 (scripts/fig1_*)

- Megha: Fig 2 (scripts/fig2_*)

- Varsha: setup + comparing our results to the paper

