# fig2_02_run_one.R -- one semi-synthetic replicate, all methods.
# Step 2 of Fig 2: build ONE semi-synthetic dataset (seed = replicate number) and run every method.
# One cluster array task runs one replicate. Output: results/fig2/repXX_nYYY.rds
# Usage: Rscript scripts/fig2_02_run_one.R <replicate> <n per condition, 0 = all samples>
args <- commandArgs(trailingOnly = TRUE)
rep_id <- as.integer(args[1]); n_per <- as.integer(args[2])
cores  <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1"))
source("scripts/fig2_functions.R")

out <- sprintf("results/fig2/rep%02d_n%03d.rds", rep_id, n_per)
if (file.exists(out)) { cat("Already done:", out, "\n"); quit(save = "no") }

real      <- readRDS("data/fig2/real_counts.rds")
true_degs <- readRDS("data/fig2/true_degs.rds")

ss <- make_semisynthetic(real$counts, real$n1, true_degs, seed = rep_id, n_per = n_per)
cat("Replicate", rep_id, "| n per condition:", ss$n1, "&", ncol(ss$counts) - ss$n1,
    "| positives:", length(ss$positives), "\n")

t0 <- Sys.time()
res <- run_all_methods(ss$counts, ss$n1, cores)
cat("Done in", round(difftime(Sys.time(), t0, units = "mins"), 1), "min\n")

dir.create("results/fig2", recursive = TRUE, showWarnings = FALSE)
saveRDS(list(res = res, positives = ss$positives, rep = rep_id, n = n_per), out)
