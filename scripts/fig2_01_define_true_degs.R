# fig2_01_define_true_degs.R -- build the real heart AA vs LV dataset and define true DEGs.
# Step 1 of Fig 2: load GTEx counts, keep the genotyped-donor samples the authors used, and
# define the true DEGs. Output: data/fig2/real_counts.rds, data/fig2/true_degs.rds
# Run from the repo root as a batch job (DESeq2 on ~760 samples is slow).
source("scripts/fig2_functions.R")
cores <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1"))
dir.create("data/fig2", recursive = TRUE, showWarnings = FALSE)

RAW <- "/scratch/raghavendra.v/deg_fdr_project/data/raw"
aa <- read_gct(file.path(RAW, "gene_reads_2017-06-05_v8_heart_atrial_appendage.gct.gz"))
lv <- read_gct(file.path(RAW, "gene_reads_2017-06-05_v8_heart_left_ventricle.gct.gz"))
cat("All samples: AA =", ncol(aa), " LV =", ncol(lv), "\n")       # expect 429 / 432

# Authors used "*.wtGeno.gene_readCount.tsv" = samples from GENOTYPED donors (the GTEx v8 eQTL set:
# 372 AA / 386 LV). We rebuild that set from the GTEx v8 eQTL covariate files (one column per donor).
keep_eqtl <- function(m, covfile) {
  donors <- scan(covfile, what = "", nlines = 1, quiet = TRUE)[-1]  # header: ID GTEX-XXXX ...
  sdonor <- sub("^(GTEX-[^-]+)-.*$", "\\1", colnames(m))
  m <- m[, sdonor %in% donors & !duplicated(sdonor), drop = FALSE]
  m
}
COV <- "data/fig2/GTEx_Analysis_v8_eQTL_covariates"
aa <- keep_eqtl(aa, file.path(COV, "Heart_Atrial_Appendage.v8.covariates.txt"))
lv <- keep_eqtl(lv, file.path(COV, "Heart_Left_Ventricle.v8.covariates.txt"))
cat("Genotyped-donor samples: AA =", ncol(aa), " LV =", ncol(lv), " (paper: 372 / 386)\n")

stopifnot(identical(rownames(aa), rownames(lv)))
counts <- cbind(aa, lv)                    # condition 1 = atrial appendage, as in the authors' files
n1 <- ncol(aa)
cat("Genes:", nrow(counts), "\n")          # all genes kept, like the authors
saveRDS(list(counts = counts, n1 = n1), "data/fig2/real_counts.rds")

t0 <- Sys.time()
td <- define_true_degs(counts, n1, q = 1e-6, cores = cores)
cat("DEGs per method at FDR 1e-6:\n"); print(sapply(td$calls, length))
cat("TRUE DEGs (intersection of 5 methods, authors' code):", length(td$true_degs), "\n")
cat("  -> positives per semi-synthetic dataset:", floor(length(td$true_degs) / 2),
    " (authors' value per Hejblum et al. 2024: 2889)\n")
cat("dearseq calls:", length(td$dearseq_calls), " | intersection incl. dearseq:",
    length(td$true_with_dearseq), "\n")
cat("Took", round(difftime(Sys.time(), t0, units = "mins"), 1), "min\n")
saveRDS(td$true_degs, "data/fig2/true_degs.rds")
saveRDS(td, "data/fig2/true_degs_details.rds")
