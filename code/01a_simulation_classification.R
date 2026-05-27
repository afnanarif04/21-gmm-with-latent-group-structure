# =============================================================================
# sim_FINAL_classification_T.R
# TABLE 1 — Classification consistency as T grows (Theorem 1, T -> infinity)
#
# Demonstrates: misclassification frequency -> 0 as T increases, at fixed N.
# This is the numerical counterpart of the classification-consistency result.
# Groups differ in BOTH gamma and beta.
#
# Design (matches the grouped-heterogeneity literature, e.g. Bonhomme-Manresa
# 2015; Su-Shi-Phillips 2016, where T grows to identify group membership):
#   N    in {100, 200}
#   T    in {7, 10, 15, 20}        <- the key axis: accuracy must rise in T
#   gamma0 in {0.4}                <- g1 = 0.7, g2 = 0.1   (gamma separation 0.3)
#   beta:  g1 = 0.75, g2 = 0.05    (beta separation 0.35)
#   G0 = 2 (equal split)
#   R  = 1000 replications
#
# Run:  source("sim_FINAL_classification_T.R")
# Saves: results_classification_T.rds  and prints a summary table.
# =============================================================================

# Set working directory to this script's location (code/). Works in RStudio or Rscript.
if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
  setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
} else {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- sub("^--file=", "", args[grep("^--file=", args)])
  if (length(file_arg) > 0) setwd(dirname(normalizePath(file_arg)))
}
OUTPUT_DIR <- file.path("..", "output")
source("bc_functions.R")
library(parallel)

# ---- settings ---------------------------------------------------------------
R          <- 1000L
N_grid     <- c(100L, 200L)
T_grid     <- c(7L, 10L, 15L, 20L)
gamma0     <- 0.4
gsep       <- 0.30                    # gamma_g1 = 0.70, gamma_g2 = 0.10
bsep       <- 0.35                    # beta_g1  = 0.75, beta_g2  = 0.05
gamma_vec  <- c(gamma0 + gsep, gamma0 - gsep)
beta_vec   <- c(0.40 + bsep, 0.40 - bsep)
n_starts   <- 20L

# ---- Windows-safe parallel setup -------------------------------------------
# mclapply uses fork (Mac/Linux only). Windows requires PSOCK cluster.
IS_WIN <- .Platform$OS.type == "windows"
n_cores <- max(1L, detectCores() - 1L)

run_parallel <- function(R, FUN, N, T) {
  args <- list(N = N, T = T)
  if (IS_WIN) {
    cl <- makeCluster(n_cores)
    clusterExport(cl, varlist = c("gamma_vec","beta_vec","n_starts"),
                  envir = environment())
    # Pass the working directory to each worker
    wd <- getwd()
    clusterExport(cl, "wd", envir = environment())
    clusterEvalQ(cl, { setwd(wd); source("bc_functions.R") })
    res <- parLapply(cl, seq_len(R), FUN, N = N, T = T)
    stopCluster(cl)
    res
  } else {
    mclapply(seq_len(R), FUN, N = N, T = T, mc.cores = n_cores)
  }
}

cat("=================================================================\n")
cat("TABLE 1 — Classification consistency in T (BC-MOM-LGS)\n")
cat(sprintf("R=%d  N in {%s}  T in {%s}\n", R,
            paste(N_grid, collapse=","), paste(T_grid, collapse=",")))
cat(sprintf("gamma=(%.2f, %.2f)  beta=(%.2f, %.2f)\n",
            gamma_vec[1], gamma_vec[2], beta_vec[1], beta_vec[2]))
cat("Expect: classification accuracy RISES with T toward 100%.\n")
cat("=================================================================\n\n")

# ---- one replication --------------------------------------------------------
one_rep <- function(r, N, T) {
  seed_r <- r*131L + N + T*23L
  d <- generate_panel(N, T, gamma_vec, beta_vec, seed = seed_r)
  y<-d$y; ylag<-d$ylag; x<-d$x; tg<-d$true_g
  out <- list(acc = NA, g_correct = NA, miscls = NA)
  tryCatch({
    fit  <- bc_mom_lgs(y, ylag, x, G = 2L, T = T, n_starts = n_starts)
    perm <- match_groups_2(fit$theta_g[,1], gamma_vec)
    labr <- perm[fit$labels]
    out$acc       <- mean(labr == tg)
    out$miscls    <- mean(labr != tg)
    out$g_correct <- as.integer(ic_select_G(y, ylag, x, T,
                                  G_max = 4L, n_starts_ic = 10L) == 2L)
  }, error = function(e) NULL)
  out
}

# ---- run --------------------------------------------------------------------
all_res <- list(); ctr <- 0L
for (N in N_grid) for (T in T_grid) {
  ctr <- ctr + 1L
  cat(sprintf("Cell %d: N=%d  T=%d ...\n", ctr, N, T))
  reps <- run_parallel(R, one_rep, N = N, T = T)
  acc  <- mean(sapply(reps, `[[`, "acc"),       na.rm = TRUE)
  mis  <- mean(sapply(reps, `[[`, "miscls"),    na.rm = TRUE)
  gcor <- mean(sapply(reps, `[[`, "g_correct"), na.rm = TRUE)
  all_res[[ctr]] <- list(N=N, T=T, class_acc=acc, miscls=mis, G_correct=gcor)
  cat(sprintf("   ClassAcc=%.1f%%  Miscls=%.1f%%  G_correct=%.1f%%\n\n",
              100*acc, 100*mis, 100*gcor))
}

saveRDS(all_res, file.path(OUTPUT_DIR, "results_classification_T.rds"))

cat("\n=== TABLE 1: Classification consistency in T ===\n")
cat(sprintf("%-5s %-4s | %-10s %-10s %-10s\n",
            "N","T","ClassAcc%","Miscls%","G_correct%"))
cat(paste(rep("-",46), collapse=""), "\n")
for (res in all_res)
  cat(sprintf("%-5d %-4d | %-10.1f %-10.1f %-10.1f\n",
              res$N, res$T, 100*res$class_acc, 100*res$miscls, 100*res$G_correct))
cat("\nReading: within each N, classification accuracy should INCREASE with T,\n")
cat("and misclassification frequency should DECREASE toward 0.\n")
