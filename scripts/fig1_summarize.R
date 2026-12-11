P   <- "results/fig1/permutations"
OUT <- "results/fig1/summary"; dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
getg <- function(f) { x <- readLines(f)[-1]; x <- x[nzchar(x)]; sub("\t.*", "", x) }
orig <- list(d = "results/fig1/original/real.d.tsv",
             e = "results/fig1/original/real.e.legacy.tsv",
             w = "results/fig1/original/real.w.tsv")
name  <- c(d = "DESeq2", e = "edgeR", w = "Wilcoxon")
paper <- list(d = c(pct_more = 84.88, genes50 = 30,  orig50 = 22),
              e = c(pct_more = 78.89, genes50 = 233, orig50 = 194),
              w = c(pct_more = NA,    genes50 = NA,  orig50 = NA))
for (m in names(orig)) {
  files <- sort(list.files(P, pattern = paste0("^perm_[0-9]{4}\\.", m, "\\.tsv$"), full.names = TRUE))
  n <- length(files); if (n == 0) next
  og   <- getg(orig[[m]])
  sets <- lapply(files, getg)
  cnt  <- lengths(sets)
  ovl  <- sapply(sets, function(s) sum(s %in% og))
  freq <- sort(table(unlist(sets)), decreasing = TRUE)
  g50  <- names(freq)[freq >= 0.5 * n]
  cat(sprintf("\n=== %s  (%d permutations, %d original DEGs) ===\n", name[m], n, length(og)))
  cat(sprintf("Permuted DEGs: mean %.1f, SD %.1f, median %d, range %d-%d\n",
              mean(cnt), sd(cnt), as.integer(median(cnt)), min(cnt), max(cnt)))
  cat(sprintf("%% perms with MORE DEGs than original: %.2f%%   (paper: %s)\n",
              100 * mean(cnt > length(og)), paper[[m]]["pct_more"]))
  cat(sprintf("Genes called DEG in >=50%% of perms:   %d   (paper: %s)\n",
              length(g50), paper[[m]]["genes50"]))
  cat(sprintf("Original DEGs called in >=50%% perms:  %d of %d   (paper: %s)\n",
              sum(og %in% g50), length(og), paper[[m]]["orig50"]))
  cat(sprintf("Original DEGs per perm (Fig 1C): mean %.1f, SD %.1f\n", mean(ovl), sd(ovl)))
  write.table(data.frame(perm = sub(".*perm_([0-9]{4}).*", "\\1", files), n_DEGs = cnt, n_overlap_orig = ovl),
              file.path(OUT, paste0(name[m], ".per_permutation.tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(data.frame(gene = names(freq), n_perms = as.integer(freq), n_total = n),
              file.path(OUT, paste0(name[m], ".gene_frequency.tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
}
