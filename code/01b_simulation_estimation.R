# =============================================================================
# sim_FINAL_estimation_NT.R
# TABLE 2 — Estimator performance: bias, RMSE, size in (N, T)
#
# Compares four estimators of the group-specific gamma:
#   WG      Within-Groups (Nickell-biased benchmark)
#   Pool    Pooled GJK bias-corrected, ignores groups (misspecified)
#   LGS     BC-MOM-LGS, groups estimated (proposed, feasible)
#   Oracle  GJK with KNOWN groups (infeasible lower bound)
#
# Groups differ in BOTH gamma and beta (same DGP as Table 1).
#
# Design:
#   N    in {100, 200, 500}
#   T    in {7, 10, 15}
#   gamma0 = 0.4   ->  g1 = 0.70, g2 = 0.10
#   beta:  g1 = 0.75, g2 = 0.05
#   R  = 1000
#
# Run:  source("sim_FINAL_estimation_NT.R")
# Saves: results_estimation_NT.rds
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

R          <- 1000L
N_grid     <- c(100L, 200L, 500L)
T_grid     <- c(7L, 10L, 15L)
gamma0     <- 0.4
gsep       <- 0.30
bsep       <- 0.35
gamma_vec  <- c(gamma0 + gsep, gamma0 - gsep)   # 0.70, 0.10
beta_vec   <- c(0.40 + bsep, 0.40 - bsep)       # 0.75, 0.05
n_starts   <- 20L

# ---- Windows-safe parallel setup -------------------------------------------
IS_WIN <- .Platform$OS.type == "windows"
n_cores <- max(1L, detectCores() - 1L)

run_parallel <- function(R, FUN, N, T) {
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
cat("TABLE 2 — Estimator bias / RMSE / size (BC-MOM-LGS)\n")
cat(sprintf("R=%d  N in {%s}  T in {%s}\n", R,
            paste(N_grid, collapse=","), paste(T_grid, collapse=",")))
cat(sprintf("gamma=(%.2f, %.2f)  beta=(%.2f, %.2f)\n",
            gamma_vec[1], gamma_vec[2], beta_vec[1], beta_vec[2]))
cat("=================================================================\n\n")

one_rep <- function(r, N, T) {
  seed_r <- r*149L + N + T*29L
  d <- generate_panel(N, T, gamma_vec, beta_vec, seed = seed_r)
  y<-d$y; ylag<-d$ylag; x<-d$x; tg<-d$true_g; gbar<-mean(gamma_vec)
  out <- list(b_wg=NA, r_wg=NA, s_wg=NA,
              b_pool=NA, r_pool=NA,
              b_g1=NA, b_g2=NA, r_lgs=NA, s_g1=NA,
              b_or1=NA, b_or2=NA, r_or=NA, acc=NA)

  tryCatch({ f<-wg_estimator(y,ylag,x)
    out$b_wg<-f$gamma-gbar; out$r_wg<-(f$gamma-gbar)^2
    out$s_wg<-as.integer(abs((f$gamma-gbar)/f$se_gamma)>1.96) }, error=function(e)NULL)

  tryCatch({ f<-pooled_bc(y,ylag,x,T)
    out$b_pool<-f$gamma-gbar; out$r_pool<-(f$gamma-gbar)^2 }, error=function(e)NULL)

  tryCatch({
    fit<-bc_mom_lgs(y,ylag,x,2L,T,n_starts=n_starts)
    perm<-match_groups_2(fit$theta_g[,1],gamma_vec)
    tm<-fit$theta_g[perm,,drop=FALSE]; labr<-perm[fit$labels]
    out$acc<-mean(labr==tg)
    out$b_g1<-tm[1,1]-gamma_vec[1]; out$b_g2<-tm[2,1]-gamma_vec[2]
    out$r_lgs<-mean(c(out$b_g1^2,out$b_g2^2))
    idx1<-which(labr==1L)
    if(length(idx1)>4L){ f1<-bc_estimate_group(y,ylag,x,idx1,T)
      out$s_g1<-as.integer(abs((f1$gamma-gamma_vec[1])/f1$se_gamma)>1.96) }
  }, error=function(e)NULL)

  tryCatch({ or<-oracle_estimator(y,ylag,x,tg,T)
    out$b_or1<-or[[1]]$gamma-gamma_vec[1]; out$b_or2<-or[[2]]$gamma-gamma_vec[2]
    out$r_or<-mean(c(out$b_or1^2,out$b_or2^2)) }, error=function(e)NULL)
  out
}

all_res<-list(); ctr<-0L
for (N in N_grid) for (T in T_grid) {
  ctr<-ctr+1L
  cat(sprintf("Cell %d: N=%d T=%d ...\n", ctr, N, T))
  reps <- run_parallel(R, one_rep, N=N, T=T)
  s  <- function(f) mean(sapply(reps,`[[`,f), na.rm=TRUE)
  sr <- function(f) sqrt(mean(sapply(reps,`[[`,f), na.rm=TRUE))
  res<-list(N=N,T=T,
    bias_wg=s("b_wg"), rmse_wg=sr("r_wg"), size_wg=s("s_wg"),
    bias_pool=s("b_pool"), rmse_pool=sr("r_pool"),
    bias_lgs_g1=s("b_g1"), bias_lgs_g2=s("b_g2"),
    rmse_lgs=sr("r_lgs"), size_lgs=s("s_g1"),
    bias_or_g1=s("b_or1"), bias_or_g2=s("b_or2"), rmse_or=sr("r_or"),
    class_acc=s("acc"))
  all_res[[ctr]]<-res
  cat(sprintf("   WG b=%+.4f r=%.4f | Pool b=%+.4f | LGS g1=%+.4f g2=%+.4f r=%.4f | Or r=%.4f | Acc=%.1f%%\n\n",
      res$bias_wg,res$rmse_wg,res$bias_pool,
      res$bias_lgs_g1,res$bias_lgs_g2,res$rmse_lgs,res$rmse_or,100*res$class_acc))
}

saveRDS(all_res, file.path(OUTPUT_DIR, "results_estimation_NT.rds"))

cat("\n=== TABLE 2: Estimator bias / RMSE / size ===\n")
cat(sprintf("%-4s %-3s | %-8s %-7s %-6s | %-8s %-7s | %-8s %-8s %-7s %-6s | %-8s %-7s | %-5s\n",
    "N","T","WG_b","WG_r","WG_sz","Pool_b","Pool_r",
    "LGSg1_b","LGSg2_b","LGS_r","LGS_sz","Or_b1","Or_r","Acc%"))
for (res in all_res)
  cat(sprintf("%-4d %-3d | %+8.4f %7.4f %6.3f | %+8.4f %7.4f | %+8.4f %+8.4f %7.4f %6.3f | %+8.4f %7.4f | %5.1f\n",
      res$N,res$T,res$bias_wg,res$rmse_wg,res$size_wg,
      res$bias_pool,res$rmse_pool,
      res$bias_lgs_g1,res$bias_lgs_g2,res$rmse_lgs,res$size_lgs,
      res$bias_or_g1,res$rmse_or,100*res$class_acc))
