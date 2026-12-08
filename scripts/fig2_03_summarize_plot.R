# fig2_03_summarize_plot.R -- average over replicates and draw Fig 2A / 2B
# Step 3 of Fig 2: average FDR and power over replicates and plot Fig 2A (full data) and Fig 2B
# (down-sampled). Output: results/fig2/summary/*.csv and *.pdf
source("scripts/fig2_functions.R")
suppressPackageStartupMessages({ library(ggplot2); library(dplyr) })   # no tidyr needed

files <- list.files("results/fig2", pattern = "^rep.*\\.rds$", full.names = TRUE)
thr_A <- c(1e-5, 1e-4, 1e-3, 0.01, 0.05)     # authors' thresholds for Fig 2A
thr_B <- c(0.1, 0.01)                        # Fig 2B panels

evals <- bind_rows(lapply(files, function(f) {
  r <- readRDS(f); th <- if (r$n == 0) thr_A else thr_B
  bind_rows(lapply(names(r$res), function(m) {
    e <- eval_method(r$res[[m]], r$positives, th)
    if (!is.null(e)) e$method <- m
    e
  })) %>% mutate(rep = r$rep, n = r$n)
}))
dir.create("results/fig2/summary", showWarnings = FALSE)
write.csv(evals, "results/fig2/summary/all_replicates_metrics.csv", row.names = FALSE)

summ <- evals %>% group_by(n, method, threshold) %>%
  summarise(n_reps = n(), FDR = mean(FDP), power = mean(power),
            power_at_actual = mean(power_at_actual), .groups = "drop")
write.csv(summ, "results/fig2/summary/summary_metrics.csv", row.names = FALSE)
print(as.data.frame(summ %>% filter(n == 0)), digits = 3)

labs3 <- c(FDR = "Actual FDR", power = "Power (claimed FDR)", power_at_actual = "Power (actual FDR)")
cols <- c(edgeR = "#C88CD2", limma = "#A9BF5F", DESeq2 = "#E2BA49", Wilcoxon = "#0068B2",
          NOISeq = "#82D1A9", dearseq = "#D9534F")

# wide -> long (one row per method x threshold x metric) without tidyr
long <- function(d) bind_rows(lapply(names(labs3), function(m)
  d %>% mutate(metric = factor(labs3[[m]], levels = labs3), value = .data[[m]]))) 

if (any(summ$n == 0)) {
  dA <- long(filter(summ, n == 0))
  pA <- ggplot(dA, aes(threshold, value, colour = method)) +
    geom_line() + geom_point(size = 1.6) +
    geom_abline(data = data.frame(metric = factor("Actual FDR", levels = labs3)),
                aes(slope = 1, intercept = 0), linetype = "dashed", colour = "grey40") +
    facet_wrap(~ metric, scales = "free_y") + scale_x_log10() + scale_colour_manual(values = cols) +
    labs(x = "Target FDR threshold (log scale)", y = NULL,
         title = "Reproduced Fig 2A: GTEx heart atrial appendage vs left ventricle, semi-synthetic data") +
    theme_bw()
  ggsave("results/fig2/summary/fig2A_reproduced.pdf", pA, width = 12, height = 4)
}
if (any(summ$n > 0)) {
  dB <- long(filter(summ, n > 0)) %>% mutate(threshold = paste0("Target FDR ", threshold * 100, "%"))
  pB <- ggplot(dB, aes(n, value, colour = method)) + geom_line() + geom_point(size = 1.4) +
    facet_grid(threshold ~ metric, scales = "free_y") + scale_x_log10() +
    scale_colour_manual(values = cols) +
    labs(x = "Samples per condition (log scale)", y = NULL, title = "Reproduced Fig 2B") + theme_bw()
  ggsave("results/fig2/summary/fig2B_reproduced.pdf", pB, width = 12, height = 6)
}
