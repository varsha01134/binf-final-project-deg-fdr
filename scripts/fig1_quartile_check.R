D <- "/scratch/okeefe.kee/degfdr/zenodo_v6/immuno"
real <- factor(scan(file.path(D, "GSE91061_BMS038109Sample.conditions.tsv"), what = "", quiet = TRUE))
perm <- as.matrix(read.table(file.path(D, "GSE91061_BMS038109Sample.permutedConditionLabel.1000.tsv")))
lv <- levels(real)                       # "On" "Pre" (alphabetical, as in the authors' script)
pre_idx <- which(real == lv[2])
ratio <- round(rowMeans(perm[, pre_idx] == lv[2]), 4)   # fraction of real-Pre still labelled Pre
q <- quantile(ratio)
keep <- ratio >= q[2] & ratio <= q[4]
cat(sprintf("Q1 = %.4f, Q3 = %.4f, permutations kept: %d (target 668)\n", q[2], q[4], sum(keep)))
for (m in c("DESeq2", "edgeR")) {
  x <- read.delim(sprintf("results/fig1/summary/%s.per_permutation.tsv", m))
  n_orig <- c(DESeq2 = 144, edgeR = 319)[m]
  sub <- x$n_DEGs[keep]
  cat(sprintf("%s: %% kept perms with MORE DEGs than original = %.2f%% (%d/%d)\n",
              m, 100 * mean(sub > n_orig), sum(sub > n_orig), length(sub)))
}
write.table(data.frame(perm = 1:1000, ratio_pre = ratio, kept_Q1_Q3 = keep),
            "results/fig1/summary/permutation_quartile_filter.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
