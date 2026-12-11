suppressMessages(library(ggplot2))
S <- "results/fig1/summary"; O <- "results/fig1/original"
FIG <- "results/fig1/figures"; dir.create(FIG, showWarnings = FALSE, recursive = TRUE)
N_GENES <- 22067; N_PERM <- 1000
methods <- c("DESeq2", "edgeR", "Wilcoxon")
orig_files <- c(DESeq2 = "real.d.tsv", edgeR = "real.e.legacy.tsv", Wilcoxon = "real.w.tsv")
getg <- function(f) { x <- readLines(f)[-1]; x <- x[nzchar(x)]; sub("\t.*", "", x) }
orig_n <- sapply(orig_files, function(f) length(getg(file.path(O, f))))
theme_set(theme_classic(base_size = 12) +
          theme(axis.text = element_text(color = "black"),
                panel.border = element_rect(fill = NA, color = "black")))
save_plot <- function(p, name, w, h) {
  ggsave(file.path(FIG, paste0(name, ".png")), p, width = w, height = h, dpi = 300)
  ggsave(file.path(FIG, paste0(name, ".pdf")), p, width = w, height = h)
}

## ---- Panels A and C: mean +/- SD bars, red diamond = original-data DEG count ----
pp <- do.call(rbind, lapply(methods, function(m) {
  x <- read.delim(file.path(S, paste0(m, ".per_permutation.tsv"))); x$method <- m; x }))
pp$method <- factor(pp$method, levels = methods)
bar_panel <- function(col, ylab, name) {
  s <- data.frame(method = factor(methods, levels = methods),
                  mean = tapply(pp[[col]], pp$method, mean)[methods],
                  sd   = tapply(pp[[col]], pp$method, sd)[methods],
                  orig = orig_n[methods])
  s$lo <- pmax(s$mean - s$sd, 0); s$hi <- s$mean + s$sd
  p <- ggplot(s, aes(method, mean)) +
    geom_col(fill = "grey35", width = 0.7) +
    geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.2) +
    geom_point(aes(y = orig), color = "red", shape = 18, size = 4) +
    scale_y_continuous(name = ylab, sec.axis = sec_axis(~ . / N_GENES * 100, name = "% of all genes")) +
    labs(x = NULL, caption = "Red diamond = # DEGs from the original data") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  save_plot(p, name, 4, 4.8)
  print(s[, c("method", "mean", "sd", "orig")], row.names = FALSE)
}
cat("\n== Panel A: DEGs per permuted dataset ==\n")
bar_panel("n_DEGs", "# of identified DEGs\nfrom permuted data", "Fig1A_permuted_DEG_counts")
cat("\n== Panel C: DEGs shared by original and permuted data ==\n")
bar_panel("n_overlap_orig", "# of DEGs identified from\nboth original and permuted data", "Fig1C_overlap_with_original")

## ---- Panel B: how many permutations call each gene (log2(y+1) axis like the paper) ----
gf <- do.call(rbind, lapply(methods, function(m) {
  x <- read.delim(file.path(S, paste0(m, ".gene_frequency.tsv")))
  if (nrow(x) == 0) return(NULL)
  data.frame(method = m, n_perms = x$n_perms) }))
gf$method <- factor(gf$method, levels = methods)
log2p1 <- scales::trans_new("log2p1", function(x) log2(x + 1), function(x) 2^x - 1)
pB <- ggplot(gf, aes(n_perms)) +
  geom_histogram(binwidth = 25, boundary = 0, fill = "black", color = "white") +
  facet_wrap(~ method, nrow = 1) +
  scale_y_continuous(trans = log2p1, breaks = c(0, 3, 15, 63, 255, 1023, 4095, 16383)) +
  scale_x_continuous(breaks = c(1, 401, 801), labels = c("1\n(0.1%)", "401\n(40.1%)", "801\n(80.1%)")) +
  coord_cartesian(xlim = c(0, N_PERM)) +
  labs(x = "# of permuted datasets where a gene is wrongly identified as a DEG", y = "# of identified DEGs")
save_plot(pB, "Fig1B_gene_frequency_histogram", 9, 3.8)

## ---- Panel D: % of permutations calling each original DEG vs its |log2FC| rank ----
dd <- do.call(rbind, lapply(c("DESeq2", "edgeR"), function(m) {
  t <- read.table(file.path(O, orig_files[m]), header = TRUE, sep = "\t", quote = "", check.names = FALSE)
  lfc <- if (m == "DESeq2") t$log2FoldChange else t$logFC
  f <- read.delim(file.path(S, paste0(m, ".gene_frequency.tsv")))
  pct <- 100 * f$n_perms[match(rownames(t), f$gene)] / N_PERM
  pct[is.na(pct)] <- 0
  d <- data.frame(method = m, gene = rownames(t), abslfc = abs(lfc), pct = pct)
  d <- d[order(-d$abslfc), ]; d$rank <- seq_len(nrow(d)); d }))
rho <- sapply(split(dd, dd$method), function(d) cor(d$rank, d$pct, method = "spearman"))
lab <- data.frame(method = names(rho), label = sprintf("Spearman's rho = %.2f", rho))
pD <- ggplot(dd, aes(rank, pct)) +
  geom_point(alpha = 0.7, size = 1.5) +
  geom_smooth(method = "loess", formula = y ~ x, se = TRUE) +
  geom_text(data = lab, aes(x = Inf, y = Inf, label = label), hjust = 1.1, vjust = 1.5, inherit.aes = FALSE) +
  facet_wrap(~ method, scales = "free_x") +
  labs(x = "Rank of abs. log2(fold-change) (high to low) of DEGs from the original data",
       y = "% of permuted datasets where\na gene is wrongly identified as a DEG")
save_plot(pD, "Fig1D_FDR_vs_foldchange", 8, 4)
write.table(dd, file.path(S, "Fig1D_original_DEGs_rank_pct.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("\n== Panel D: Spearman rho (paper: DESeq2 -0.70, edgeR -0.61) ==\n"); print(round(rho, 2))
cat("\nFigures written to", FIG, "\n")
