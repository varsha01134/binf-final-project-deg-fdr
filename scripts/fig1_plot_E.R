suppressMessages({library(clusterProfiler); library(org.Hs.eg.db); library(ggplot2)})
P <- "results/fig1/permutations"; S <- "results/fig1/summary"; FIG <- "results/fig1/figures"
getg <- function(f) { x <- readLines(f)[-1]; x <- x[nzchar(x)]; sub("\t.*", "", x) }
keep <- read.delim(file.path(S, "permutation_quartile_filter.tsv"))
subsets <- list(Q1Q3_668 = which(keep$kept_Q1_Q3), all_1000 = 1:1000)
theme_set(theme_classic(base_size = 11) + theme(axis.text = element_text(color = "black")))
for (sname in names(subsets)) {
  idx <- subsets[[sname]]; n <- length(idx); top <- list()
  for (m in c(DESeq2 = "d", edgeR = "e")) {
    meth <- names(which(c(DESeq2 = "d", edgeR = "e") == m))
    sets <- lapply(sprintf("%s/perm_%04d.%s.tsv", P, idx, m), getg)
    freq <- table(unlist(sets))
    genes <- names(freq)[freq > 0.1 * n]
    ego <- enrichGO(genes, OrgDb = org.Hs.eg.db, keyType = "SYMBOL", ont = "BP",
                    pvalueCutoff = 0.05, qvalueCutoff = 0.05)
    df <- as.data.frame(ego); df <- df[order(df$p.adjust), ]
    write.table(df, file.path(S, sprintf("Fig1E_GO_%s_%s.tsv", meth, sname)), sep = "\t", quote = FALSE, row.names = FALSE)
    cat(sprintf("\n== %s, %s: %d genes in >10%% of %d perms, %d enriched BP terms. Top 5:\n",
                meth, sname, length(genes), n, nrow(df)))
    t5 <- head(df, 5)
    print(data.frame(term = t5$Description, neglog10_padj = round(-log10(t5$p.adjust), 1)), row.names = FALSE)
    if (nrow(t5)) top[[meth]] <- data.frame(method = meth, term = t5$Description, score = -log10(t5$p.adjust))
  }
  if (!length(top)) next
  d <- do.call(rbind, top)
  d$key <- factor(paste(d$method, d$term, sep = "|"), levels = rev(paste(d$method, d$term, sep = "|")))
  p <- ggplot(d, aes(score, key)) + geom_col(fill = "#2C5E87", width = 0.8) +
    facet_wrap(~ method, ncol = 1, scales = "free_y") +
    scale_y_discrete(labels = function(x) sub("^[^|]*\\|", "", x)) +
    labs(x = "-log10(p.adjust)", y = NULL, title = sprintf("GO BP, genes in >10%% of %d permutations", n))
  ggsave(file.path(FIG, sprintf("Fig1E_GO_%s.png", sname)), p, width = 7, height = 5, dpi = 300)
  ggsave(file.path(FIG, sprintf("Fig1E_GO_%s.pdf", sname)), p, width = 7, height = 5)
}
