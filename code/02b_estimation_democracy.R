# =============================================================================
# 04_estimate_democracy.R
# BC-MOM-LGS applied to INCOME AND DEMOCRACY across countries.
#
# Replication spirit: Bonhomme & Manresa (2015, Econometrica) used income and
# democracy panel data to illustrate grouped patterns of heterogeneity.
# This script applies BC-MOM-LGS (our proposed estimator) to identify latent
# groups in the democracy-income nexus.
#
# Model:
#   dem_it = alpha_i + delta_t + gamma_g * dem_{i,t-1}
#                               + beta_g  * lgdp_{i,t} + u_it
#
# where dem_it  = fhpolrigaug (Freedom House democracy index, 0-1)
#       lgdp_it = lrgdpch (log real GDP per capita)
#
# Data: Acemoglu, Johnson, Robinson & Yared (2008, AER)
#       5-year panel: T=9 periods (1960-2000), N=56 countries  [primary]
#       or T=8 periods (1965-2000), N=73 countries              [extended]
#
# INPUT  : democracy_5yr_clean.csv  (T=9, N=56) — PRIMARY
#          democracy_8yr_clean.csv  (T=8, N=73) — optional, change USE_T below
# OUTPUT : democracy_results.rds + democracy_group_membership.csv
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
source("bc_functions.R")    # single-regressor version

# ---- settings ---------------------------------------------------------------
USE_T <- 9L     # 9 = balanced 1960-2000 (N=56); change to 8 for 1965-2000 (N=73)
csv_file <- if (USE_T == 9L) "democracy_5yr_clean.csv" else "democracy_8yr_clean.csv"

# ---- 1. load and prepare panel ----------------------------------------------
dat <- read.csv(file.path(DATA_DIR, csv_file), stringsAsFactors = FALSE)
cat(sprintf("Read %s: %d rows\n", csv_file, nrow(dat)))

dat <- dat[!is.na(dat$fhpolrigaug) & !is.na(dat$lrgdpch), ]
dat <- dat[order(dat$code, dat$year), ]

countries <- sort(unique(dat$code))
years     <- sort(unique(dat$year))
N <- length(countries); T_full <- length(years)
cat(sprintf("Panel: N=%d countries, T=%d 5-year periods (%d-%d)\n",
            N, T_full, min(years), max(years)))

mat_of <- function(col) {
  m <- matrix(NA_real_, N, T_full,
              dimnames = list(countries, as.character(years)))
  for (i in seq_len(nrow(dat)))
    m[dat$code[i], as.character(dat$year[i])] <- dat[[col]][i]
  m
}
DEM  <- mat_of("fhpolrigaug")
LGDP <- mat_of("lrgdpch")

# Estimation panel: lag (periods 1..T-1) and current (periods 2..T)
Y    <- DEM[,  2:T_full, drop=FALSE]      # democracy score at t
YLAG <- DEM[,  1:(T_full-1), drop=FALSE]  # democracy score at t-1
X    <- LGDP[, 2:T_full, drop=FALSE]      # log GDP per capita at t
T_est <- ncol(Y)

if (!all(is.finite(Y)) || !all(is.finite(YLAG)) || !all(is.finite(X)))
  stop("Missing values detected — check data")

cat(sprintf("Estimation panel: N=%d, T_est=%d\n", N, T_est))
set.seed(20260522)

# ---- 2. select number of groups by IC ---------------------------------------
cat("\n--- IC group selection ---\n")
sel <- ic_select_G(Y, YLAG, X, T_est, G_max=4L, n_starts_ic=20L, C_pen=1.0)
cat(sprintf("  IC-selected G = %d\n", sel))
G_use <- max(2L, sel)
cat(sprintf("  Using G = %d\n", G_use))

# ---- 3. pooled benchmarks ---------------------------------------------------
cat("\n--- Pooled benchmarks ---\n")
wg  <- wg_estimator(Y, YLAG, X)
pbc <- pooled_bc(Y, YLAG, X, T_est)
cat(sprintf("Pooled WG : gamma=%+.4f  beta(lgdp)=%+.4f  SE=%+.4f\n",
            wg$gamma, wg$beta, wg$se_gamma))
cat(sprintf("Pooled BC : gamma=%+.4f  beta(lgdp)=%+.4f  SE=%+.4f\n",
            pbc$gamma, pbc$beta, pbc$se_gamma))

# ---- 4. BC-MOM-LGS ----------------------------------------------------------
cat(sprintf("\n--- BC-MOM-LGS (G=%d) ---\n", G_use))
fit <- bc_mom_lgs(Y, YLAG, X, G=G_use, T=T_est, n_starts=40L)

# Order groups by democracy persistence gamma (descending)
ord   <- order(fit$theta_g[,1], decreasing=TRUE)
theta <- fit$theta_g[ord, , drop=FALSE]
remap <- match(fit$labels, ord)
labels <- remap
grp_sz <- as.integer(table(factor(labels, levels=1:G_use)))

# Per-group fit statistics
grp_se <- numeric(G_use); grp_beta_se <- numeric(G_use)
for (g in 1:G_use) {
  idx <- which(labels == g)
  Yg <- Y[idx,,drop=FALSE]; YLg <- YLAG[idx,,drop=FALSE]; Xg <- X[idx,,drop=FALSE]
  f  <- bc_estimate_group(Y, YLAG, X, idx, T_est)
  grp_se[g] <- f$se_gamma
}

# ---- 5. print results table -------------------------------------------------
cat("\n=== TABLE: BC-MOM-LGS democracy results ===\n")
cat(sprintf("%-8s %5s | %9s (%6s) | %12s | %s\n",
            "Group","n","gamma","SE","beta(lgdp)","Interpretation"))
cat(paste(rep("-",62),collapse=""),"\n")
for (g in 1:G_use) {
  interp <- if (theta[g,1] > 0.8) "Highly persistent democracy" else
            if (theta[g,1] > 0.5) "Moderately persistent" else "Low persistence"
  cat(sprintf("%-8s %5d | %+9.4f (%6.4f) | %+12.4f | %s\n",
              paste0("g",g), grp_sz[g], theta[g,1], grp_se[g],
              theta[g,2], interp))
}
cat("\nNote: gamma = democracy persistence across 5-year periods.\n")
cat("      beta  = effect of log GDP per capita on democracy.\n")
cat("      Groups ordered by persistence (g1 most persistent).\n")

# ---- 6. show which countries are in each group ------------------------------
country_names <- setNames(dat$country[match(countries, dat$code)], countries)
cat("\n--- Group composition ---\n")
for (g in 1:G_use) {
  idx <- which(labels == g)
  cnames <- country_names[countries[idx]]
  cat(sprintf("g%d (%d countries): %s\n", g, length(idx),
              paste(head(sort(cnames),10), collapse=", ")))
}

# ---- 7. save ----------------------------------------------------------------
membership <- data.frame(country=countries, country_name=country_names,
                          group=labels, stringsAsFactors=FALSE)
write.csv(membership, file.path(OUTPUT_DIR, "democracy_group_membership.csv"), row.names=FALSE)

results <- list(N=N, T=T_est, G_hat=sel, G_use=G_use,
                years=years, countries=countries,
                pooled_wg=c(wg$gamma, wg$beta),
                pooled_bc=c(pbc$gamma, pbc$beta),
                theta_g=theta, group_size=grp_sz,
                gamma_se=grp_se, membership=membership)
saveRDS(results, file.path(OUTPUT_DIR, "democracy_results.rds"))
cat(sprintf("\nSaved democracy_results.rds and democracy_group_membership.csv\n"))
cat("Group sizes:", paste(sprintf("g%d=%d",1:G_use,grp_sz),collapse=", "),"\n")
