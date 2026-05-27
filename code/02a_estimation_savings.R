# =============================================================================
# 03_estimate_PWT_savings.R
# BC-MOM-LGS estimator applied to SAVINGS RATE across countries using PWT 11.0
#
# Replication spirit: Su, Shi & Phillips (2016, Econometrica) used cross-country
# savings rates to demonstrate latent group structure in panel data.
# This script applies BC-MOM-LGS (our proposed estimator) to the same context
# with a single regressor (log GDP per capita).
#
# Model:
#   savings_it = alpha_i + delta_t + gamma_g * savings_{i,t-1}
#                                  + beta_g  * lgdp_it + u_it
#
# where savings_it = csh_i (investment share of GDP, PWT variable)
#
# INPUT  : PWT_savings_clean.csv  (from EKC_data_panel.xlsx Sheet "PWT_Savings")
# OUTPUT : console results + pwt_results.rds + pwt_group_membership.csv
# =============================================================================

# Set working directory to this script's location (code/), then reference
# data in ../data/ and write output to ../output/. Works in RStudio or Rscript.
if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
  setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
} else {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- sub("^--file=", "", args[grep("^--file=", args)])
  if (length(file_arg) > 0) setwd(dirname(normalizePath(file_arg)))
}
DATA_DIR   <- file.path("..", "data")
OUTPUT_DIR <- file.path("..", "output")
source("bc_functions.R")    # single-regressor version from Monte Carlo

# ---- 1. load and prepare panel ----------------------------------------------
dat <- read.csv(file.path(DATA_DIR, "PWT_savings_clean.csv"), stringsAsFactors = FALSE)
cat(sprintf("Read PWT_savings_clean.csv: %d rows\n", nrow(dat)))

dat <- dat[dat$gdp_pc > 0 & dat$csh_i >= 0 & dat$csh_i <= 0.65, ]
dat <- dat[order(dat$countrycode, dat$year), ]

# Log GDP per capita for regressor
dat$lgdp_pc <- log(dat$gdp_pc)

countries <- sort(unique(dat$countrycode))
years     <- sort(unique(dat$year))
N <- length(countries); T_full <- length(years)
cat(sprintf("Balanced panel: N=%d countries, T=%d years (%d-%d)\n",
            N, T_full, min(years), max(years)))

mat_of <- function(col) {
  m <- matrix(NA_real_, N, T_full,
              dimnames = list(countries, as.character(years)))
  for (i in seq_len(nrow(dat)))
    m[dat$countrycode[i], as.character(dat$year[i])] <- dat[[col]][i]
  m
}
SAVINGS  <- mat_of("csh_i")
LGDP_PC  <- mat_of("lgdp_pc")

# Estimation panel
Y    <- SAVINGS[,  2:T_full, drop=FALSE]   # savings_it
YLAG <- SAVINGS[,  1:(T_full-1), drop=FALSE]
X    <- LGDP_PC[,  2:T_full, drop=FALSE]   # log GDP per capita
T_est <- ncol(Y)

if (!all(is.finite(Y)) || !all(is.finite(YLAG)) || !all(is.finite(X)))
  stop("Missing values in matrices — check data cleaning step")

cat(sprintf("Estimation panel: N=%d, T=%d\n", N, T_est))
set.seed(20260522)

# ---- 2. select number of groups by IC ---------------------------------------
cat("\n--- IC group selection ---\n")
sel <- ic_select_G(Y, YLAG, X, T_est, G_max=4L, n_starts_ic=15L)
cat(sprintf("  IC-selected G = %d\n", sel))
G_use <- max(2L, sel)
cat(sprintf("  Using G = %d\n", G_use))

# ---- 3. pooled benchmarks ---------------------------------------------------
cat("\n--- Pooled benchmarks ---\n")
wg  <- wg_estimator(Y, YLAG, X)
pbc <- pooled_bc(Y, YLAG, X, T_est)
cat(sprintf("Pooled WG : gamma=%+.4f  beta(lgdp)=%+.4f\n",
            wg$gamma, wg$beta))
cat(sprintf("Pooled BC : gamma=%+.4f  beta(lgdp)=%+.4f\n",
            pbc$gamma, pbc$beta))

# ---- 4. BC-MOM-LGS ----------------------------------------------------------
cat(sprintf("\n--- BC-MOM-LGS (G=%d) ---\n", G_use))
fit <- bc_mom_lgs(Y, YLAG, X, G=G_use, T=T_est, n_starts=30L)

# Order groups by persistence (gamma) descending
ord   <- order(fit$theta_g[,1], decreasing=TRUE)
theta <- fit$theta_g[ord, , drop=FALSE]
remap <- match(fit$labels, ord)
labels <- remap
grp_sz <- as.integer(table(factor(labels, levels=1:G_use)))

# Per-group SEs
grp_se <- numeric(G_use)
for (g in 1:G_use) {
  idx <- which(labels == g)
  f   <- bc_estimate_group(Y, YLAG, X, idx, T_est)
  grp_se[g] <- f$se_gamma
}

# ---- 5. results table -------------------------------------------------------
cat("\n=== TABLE: BC-MOM-LGS savings results ===\n")
cat(sprintf("%-8s %5s | %9s (%6s) | %9s\n","Group","n","gamma","SE","beta(lgdp)"))
cat(paste(rep("-",48),collapse=""),"\n")
for (g in 1:G_use)
  cat(sprintf("%-8s %5d | %+9.4f (%6.4f) | %+9.4f\n",
              paste0("g",g), grp_sz[g], theta[g,1], grp_se[g], theta[g,2]))
cat("\nNote: gamma = savings persistence; beta = effect of log GDP per capita.\n")
cat("Groups ordered by persistence (g1 most persistent).\n")

# ---- 6. save ----------------------------------------------------------------
membership <- data.frame(country=countries, group=labels, stringsAsFactors=FALSE)
write.csv(membership, file.path(OUTPUT_DIR, "pwt_group_membership.csv"), row.names=FALSE)

results <- list(N=N, T=T_est, G_hat=sel, G_use=G_use,
                pooled_wg=c(wg$gamma, wg$beta),
                pooled_bc=c(pbc$gamma, pbc$beta),
                theta_g=theta, group_size=grp_sz,
                gamma_se=grp_se, membership=membership)
saveRDS(results, file.path(OUTPUT_DIR, "pwt_results.rds"))
cat("\nSaved pwt_results.rds and pwt_group_membership.csv\n")
cat("Group sizes:", paste(sprintf("g%d=%d",1:G_use,grp_sz),collapse=", "),"\n")
