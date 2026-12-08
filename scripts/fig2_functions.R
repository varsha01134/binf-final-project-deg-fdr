# fig2_functions.R -- Fig 2 reproduction of Li et al. 2022 (Genome Biology 23:79)
# BINF6430 final project (reproducibility study) -- Fig 2 part.
#
# ATTRIBUTION: the method wrappers, semi-synthetic data generation and FDR/power calculations are
# adapted from the authors' code (syntheticdata.R, synthetic_subsample.R, scripts/DEGs.R) by
# Li Y, Ge X, Peng F, Li W, Li JJ. Restructured to run one replicate per cluster job.
# Authors' repository: https://github.com/xihuimeijing/DEGs_Analysis_FDR
# [Add an AI-assistance note here if your course policy requires one.]
#
# WHAT FIG 2 TESTS: can each DE method keep its false discovery rate (FDR) at the target, and how much
# power does it have? To know the truth, we build "semi-synthetic" data from real GTEx heart samples:
#   1. "true DEGs" = genes that all methods call at an extremely strict FDR (1e-6) on the real data;
#   2. keep the counts of a random half of those true DEGs untouched (these are the known positives);
#   3. shuffle every other gene's counts across samples, which destroys any tissue difference
#      (these become known negatives);
#   4. run each method and count how many calls are positives (power) vs negatives (false discoveries).
# Method settings are copied from the AUTHORS' CODE (syntheticdata.R / synthetic_subsample.R / DEGs.R),
# not just the paper text. Where the two disagree, the code is followed and the difference is noted
# with "PAPER vs CODE" so it can go in the deviations log / write-up.
#
# Convention: counts = genes x samples matrix, first n1 columns = condition 1 (atrial appendage),
# remaining columns = condition 2 (left ventricle). Genes are referred to by ROW INDEX, like the authors.

suppressPackageStartupMessages({
  library(DESeq2); library(edgeR); library(limma)
  library(NOISeq); library(dearseq); library(BiocParallel)
})

# Condition labels: 1 for the first n1 columns, 2 for the rest
cond_factor <- function(n1, n) factor(c(rep(1, n1), rep(2, n - n1)))

# Each method returns list(p = numeric vector over ALL genes (NA = not tested/filtered),
#                          adjust = TRUE if p is a raw p-value that must be BH-adjusted at evaluation)
# The same p vector is used to rank genes for "power at the actual FDR" (authors' compute_fdppow2).

# edgeR: negative-binomial model; filter lowly expressed genes, TMM-normalise, quasi-likelihood F-test
run_edger <- function(counts, n1) {                       # authors' myedger
  g <- cond_factor(n1, ncol(counts))
  y <- DGEList(counts = counts, group = g)
  keep <- filterByExpr(y)
  y <- y[keep, , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y)                                   # TMM
  design <- model.matrix(~ g)
  y <- estimateDisp(y, design)
  qlf <- glmQLFTest(glmQLFit(y, design), coef = 2)
  p <- rep(NA_real_, nrow(counts)); p[which(keep)] <- qlf$table$PValue
  list(p = p, adjust = TRUE)
}

# limma-voom: same filtering/normalisation as edgeR, then voom (log-CPM + precision weights) and a
# moderated t-test
run_limma <- function(counts, n1) {                       # authors' mylimma
  g <- cond_factor(n1, ncol(counts))
  y <- DGEList(counts = counts, group = g)
  keep <- filterByExpr(y)
  y <- y[keep, , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y)
  design <- model.matrix(~ g)
  fit <- eBayes(lmFit(voom(y, design), design))
  tt <- topTable(fit, coef = 2, number = Inf, sort.by = "none")
  p <- rep(NA_real_, nrow(counts)); p[which(keep)] <- tt$P.Value
  list(p = p, adjust = TRUE)
}

# DESeq2: negative-binomial GLM with its own normalisation and Wald test; returns BH-adjusted p-values
run_deseq2 <- function(counts, n1, cores = 1, alpha = 0.05) {   # authors' mydeseq2
  g <- cond_factor(n1, ncol(counts))
  rownames(counts) <- seq_len(nrow(counts))
  dds <- DESeqDataSetFromMatrix(counts, DataFrame(cond_idx = g), ~ cond_idx)
  dds <- DESeq(dds, parallel = cores > 1, BPPARAM = MulticoreParam(cores), quiet = TRUE)
  res <- results(dds, alpha = alpha)                        # authors: alpha = 0.05 for semi-synthetic data
  list(p = res$padj, adjust = FALSE)                        # already BH-adjusted (with independent filtering)
}

# Wilcoxon rank-sum test: non-parametric, compares ranks between the two groups gene by gene
run_wilcox <- function(counts, n1) {                      # authors' my.wilcoxon on RAW counts
  # PAPER vs CODE: paper says filterByExpr + TMM-normalised CPM; the semi-synthetic code
  # (syntheticdata.R) runs wilcox.test directly on raw, unfiltered counts. We follow the code.
  g1 <- seq_len(n1); g2 <- (n1 + 1):ncol(counts)
  p <- suppressWarnings(apply(counts, 1, function(x)
          wilcox.test(as.numeric(x[g1]), as.numeric(x[g2]), alternative = "two.sided")$p.value))
  p[is.nan(p)] <- NA                                        # all-tied genes (e.g. all zero)
  list(p = as.numeric(p), adjust = TRUE)
}

# NOISeq (noiseqbio): non-parametric; returns a probability of differential expression per gene,
# which we convert to an FDR-like value (1 - prob)
run_noiseq <- function(counts, n1) {                      # authors' my.NOISeq
  rownames(counts) <- seq_len(nrow(counts))
  conditions <- as.character(cond_factor(n1, ncol(counts)))
  dat <- NOISeq::readData(data = counts, factors = data.frame(conditions = conditions))
  res <- noiseqbio(dat, k = 0.5, norm = "tmm", factor = "conditions", random.seed = 12345,
                   filter = 1, cv.cutoff = 100, cpm = 1, plot = FALSE)
  # degenes() default q = 0.95, so only genes with prob > 0.95 get a value -- exactly as in the
  # authors' code. Consequence: NOISeq can never call more genes at FDR 10% than at 5% (worth noting).
  out <- degenes(res, q = 0.95, M = NULL)
  q <- rep(NA_real_, nrow(counts))
  if (nrow(out) > 0) q[as.numeric(rownames(out))] <- 1 - out$prob
  list(p = q, adjust = FALSE)
}

# dearseq: variance-component score test on log-CPM values (asymptotic version)
run_dearseq <- function(counts, n1, cores = 1) {
  # PAPER vs CODE: the paper's Fig 2 has six methods incl. dearseq, but syntheticdata.R only runs five.
  # We add dearseq using DEGs.R's settings with edgeR filtering + TMM log-CPM, asymptotic test (paper Methods).
  g <- cond_factor(n1, ncol(counts))
  y <- DGEList(counts = counts, group = g)
  keep <- filterByExpr(y)
  y <- y[keep, , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y, method = "TMM")
  logcpm <- cpm(y, log = TRUE)
  res <- dear_seq(exprmat = logcpm, variables2test = matrix(as.numeric(g), ncol = 1),
                  which_test = "asymptotic", preprocessed = TRUE,
                  parallel_comp = cores > 1, nb_cores = cores, progressbar = FALSE)
  p <- rep(NA_real_, nrow(counts)); p[which(keep)] <- res$pvals$rawPval
  list(p = p, adjust = TRUE)
}

# Runs one method, reports how long it took, and returns all-NA results instead of crashing the job
# if the method errors (e.g. at very small sample sizes)
safely <- function(f, name, n) {
  t0 <- Sys.time()
  out <- tryCatch(f(), error = function(e) {
    message(name, " FAILED: ", conditionMessage(e)); list(p = rep(NA_real_, n), adjust = FALSE, failed = TRUE)
  })
  message(sprintf("  %-10s %.1f min", name, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  out
}

run_all_methods <- function(counts, n1, cores = 1, with_dearseq = TRUE) {
  n <- nrow(counts)
  res <- list(
    edgeR    = safely(function() run_edger(counts, n1), "edgeR", n),
    limma    = safely(function() run_limma(counts, n1), "limma", n),
    DESeq2   = safely(function() run_deseq2(counts, n1, cores), "DESeq2", n),
    Wilcoxon = safely(function() run_wilcox(counts, n1), "Wilcoxon", n),
    NOISeq   = safely(function() run_noiseq(counts, n1), "NOISeq", n))
  if (with_dearseq) res$dearseq <- safely(function() run_dearseq(counts, n1, cores), "dearseq", n)
  res
}

# ---- true DEGs on the REAL data (authors' commented code that produced *_dis.rds), threshold 1e-6
define_true_degs <- function(counts, n1, q = 1e-6, cores = 1) {
  n <- nrow(counts); g <- cond_factor(n1, ncol(counts))
  calls <- list()
  e <- run_edger(counts, n1);  calls$edgeR <- which(p.adjust(e$p, "BH") <= q)
  l <- run_limma(counts, n1);  calls$limma <- which(p.adjust(l$p, "BH") < q)
  d <- run_deseq2(counts, n1, cores, alpha = q); calls$DESeq2 <- which(d$p <= q)
  # Wilcoxon for true DEGs: log(TMM-CPM + 1), no gene filtering (authors' commented code)
  y <- calcNormFactors(DGEList(counts)); lc <- log(cpm(y) + 1)
  w <- run_wilcox(lc, n1);     calls$Wilcoxon <- which(p.adjust(w$p, "BH") <= q)
  ns <- run_noiseq(counts, n1); calls$NOISeq <- which(ns$p <= q)
  true5 <- Reduce(intersect, calls)                         # authors' code: intersection of these 5
  extra <- tryCatch({ r <- run_dearseq(counts, n1, cores); which(p.adjust(r$p, "BH") <= q) },
                    error = function(e) { message("dearseq failed: ", conditionMessage(e)); integer(0) })
  list(true_degs = true5, calls = calls, dearseq_calls = extra,
       true_with_dearseq = intersect(true5, extra))
}

# ---- one semi-synthetic dataset (authors' syntheticdata.R / synthetic_subsample.R logic)
make_semisynthetic <- function(counts, n1, true_degs, seed, n_per = 0) {
  set.seed(seed)
  if (n_per > 0) {                                          # Fig 2B: subsample columns FIRST (as authors)
    idx <- c(sample(seq_len(n1), n_per), sample((n1 + 1):ncol(counts), n_per))
    counts <- counts[, idx]; n1 <- n_per
  }
  selected <- sample(true_degs, floor(length(true_degs) / 2))   # 50% of true DEGs kept as positives
  others <- setdiff(seq_len(nrow(counts)), selected)
  counts[others, ] <- t(apply(counts[others, , drop = FALSE], 1, sample))  # permute each other gene
  list(counts = counts, n1 = n1, positives = selected)
}

# ---- evaluation (authors' compute_fdppow and compute_fdppow2)
# For one method on one dataset and each target FDR threshold t:
#   FDP             = false calls / all calls (averaging FDP over the 50 datasets gives the actual FDR)
#   power           = true calls / number of positives, using the method's own (claimed) FDR cutoff
#   power_at_actual = rank genes by the method's p-values and take the longest top list whose REAL
#                     FDP is <= t; the fraction of positives in that list. This compares methods fairly,
#                     because a method that over-calls can look powerful only by breaking FDR control.
eval_method <- function(r, positives, thresholds) {
  if (isTRUE(r$failed) || all(is.na(r$p))) return(NULL)
  adj <- if (r$adjust) p.adjust(r$p, "BH") else r$p
  o <- order(r$p)                                           # NA last, like authors
  is_pos <- seq_along(r$p) %in% positives
  n_dis <- cumsum(is_pos[o]); fdr_i <- 1 - n_dis / seq_along(o)
  do.call(rbind, lapply(thresholds, function(t) {
    dis <- which(adj <= t)
    ok <- which(fdr_i <= t)
    data.frame(threshold = t,
               FDP = sum(!dis %in% positives) / max(length(dis), 1),
               power = sum(dis %in% positives) / length(positives),
               power_at_actual = if (length(ok)) n_dis[max(ok)] / length(positives) else 0)
  }))
}

# ---- read a GTEx v8 .gct.gz file -> integer matrix (genes x samples)
read_gct <- function(f) {
  d <- read.delim(gzfile(f), skip = 2, check.names = FALSE, stringsAsFactors = FALSE)
  m <- as.matrix(d[, grep("^GTEX-", colnames(d)), drop = FALSE])
  rownames(m) <- d$Name
  storage.mode(m) <- "integer"
  m
}
