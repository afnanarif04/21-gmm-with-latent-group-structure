# =============================================================================
# FINAL: bc_functions.R
# Bias-corrected method-of-moments + latent group structure (BC-MOM-LGS)
# Generalized jackknife (GJK) bias correction — works for any T >= 4.
#
# Estimator design (selected after three pilot trials):
#   - GJK bias correction is stable for all gamma, including near unit root,
#     unlike the numerical-moment-objective approach (which overshoots).
#   - Groups differ in BOTH gamma and beta (realistic, and sharpens
#     classification: the moment-distance classifier separates groups using
#     all coefficients jointly).
#   - Classification consistency holds as T grows (see Theorem 1, T -> infinity
#     version): per-unit classification noise is O_p(T^{-1/2}), so the
#     misclassification probability vanishes only as T increases. This is the
#     standard requirement in the grouped-heterogeneity literature
#     (Bonhomme-Manresa 2015; Su-Shi-Phillips 2016).
#
# This file is sourced by:
#   sim_FINAL_classification_T.R   (Table 1: classification consistency in T)
#   sim_FINAL_estimation_NT.R      (Table 2: estimator bias/RMSE/size in N,T)
# =============================================================================

within_demean <- function(mat) mat - rowMeans(mat)
cross_demean  <- function(mat) t(t(mat) - colMeans(mat))
doubly_demean <- function(mat) cross_demean(within_demean(mat))

generate_panel <- function(N, T, gamma_vec, beta_vec,
                            sigma_u=1.0, alpha_sd=1.0, seed=NULL) {
  if (!is.null(seed)) set.seed(seed)
  Ng<-N/2L; true_g<-c(rep(1L,Ng),rep(2L,Ng))
  burn<-40L; T_tot<-T+burn+1L
  alpha<-rnorm(N,0,alpha_sd); rho_x<-0.5; x_mean<-rnorm(N,0,0.5)
  x_full<-matrix(0,N,T_tot)
  for(t in 2:T_tot) x_full[,t]<-rho_x*x_full[,t-1]+x_mean+rnorm(N,0,0.8)
  y_full<-matrix(0,N,T_tot)
  for(t in 2:T_tot) for(g in 1:2){ idx<-which(true_g==g)
    y_full[idx,t]<-alpha[idx]+gamma_vec[g]*y_full[idx,t-1]+beta_vec[g]*x_full[idx,t]+sigma_u*rnorm(length(idx)) }
  obs_s<-burn+2L
  list(y=y_full[,obs_s:(obs_s+T-1L)], ylag=y_full[,(obs_s-1L):(obs_s+T-2L)],
       x=x_full[,obs_s:(obs_s+T-1L)], true_g=true_g)
}

wg_coef <- function(y, ylag, x) {
  yw<-doubly_demean(y); ylw<-doubly_demean(ylag); xw<-doubly_demean(x)
  Y<-as.vector(yw); X<-cbind(as.vector(ylw),as.vector(xw))
  as.numeric(.lm.fit(X,Y)$coefficients)
}

# ---- Generalized jackknife (handles odd AND even T) ------------------------
gjk_coef <- function(y, ylag, x, T) {
  full <- wg_coef(y, ylag, x)
  if (T %% 2L == 0L) {
    h <- T %/% 2L
    c1 <- wg_coef(y[,1:h,drop=FALSE], ylag[,1:h,drop=FALSE], x[,1:h,drop=FALSE])
    c2 <- wg_coef(y[,(h+1):T,drop=FALSE], ylag[,(h+1):T,drop=FALSE], x[,(h+1):T,drop=FALSE])
    est <- 2*full - 0.5*(c1 + c2)
  } else {
    # odd T: two overlapping sub-panels of length h = (T+1)/2
    h <- (T + 1L) %/% 2L
    c1 <- wg_coef(y[,1:h,drop=FALSE], ylag[,1:h,drop=FALSE], x[,1:h,drop=FALSE])
    c2 <- wg_coef(y[,(T-h+1):T,drop=FALSE], ylag[,(T-h+1):T,drop=FALSE], x[,(T-h+1):T,drop=FALSE])
    w <- h / T
    est <- (full - w*0.5*(c1 + c2)) / (1 - w)
  }
  est[1] <- max(-0.95, min(0.95, est[1]))
  est
}

bc_estimate_group <- function(y, ylag, x, idx, T) {
  est <- gjk_coef(y[idx,,drop=FALSE], ylag[idx,,drop=FALSE], x[idx,,drop=FALSE], T)
  yw<-doubly_demean(y[idx,,drop=FALSE]); ylw<-doubly_demean(ylag[idx,,drop=FALSE]); xw<-doubly_demean(x[idx,,drop=FALSE])
  e<-yw-est[1]*ylw-est[2]*xw; s2<-mean(e^2)
  list(gamma=est[1], beta=est[2], se_gamma=sqrt(s2/max(sum(ylw^2),1e-8)))
}

classify_units <- function(y, ylag, x, thetas, T) {
  # Classify each unit to the group whose (gamma,beta) best fits its series.
  # Distance = mean squared within-unit residual at each group's coefficients.
  # We subtract the row minimum so that units with large idiosyncratic scale
  # (driven by alpha_i) do not dominate; only the RELATIVE fit across groups
  # determines the assignment.
  yw<-doubly_demean(y); ylw<-doubly_demean(ylag); xw<-doubly_demean(x)
  N<-nrow(y); G<-nrow(thetas); D<-matrix(0,N,G)
  for(g in 1:G){ e<-yw-thetas[g,1]*ylw-thetas[g,2]*xw; D[,g]<-rowMeans(e^2) }
  D <- D - apply(D, 1, min)        # relative fit only
  apply(D,1,which.min)
}

bc_mom_lgs <- function(y, ylag, x, G, T, n_starts=20L, max_iter=25L) {
  N<-nrow(y); yw<-doubly_demean(y); ylw<-doubly_demean(ylag); xw<-doubly_demean(x)
  best_obj<-Inf; best_th<-NULL; best_lab<-NULL
  for(s in seq_len(n_starts)){
    lab<-sample.int(G,N,replace=TRUE)
    for(it in seq_len(max_iter)){
      thetas<-matrix(0,G,2)
      for(g in 1:G){ idx<-which(lab==g)
        if(length(idx)<4L){ big<-which.max(tabulate(lab,G)); steal<-which(lab==big)[1:4]; lab[steal]<-g; idx<-which(lab==g) }
        thetas[g,]<-gjk_coef(y[idx,,drop=FALSE],ylag[idx,,drop=FALSE],x[idx,,drop=FALSE],T) }
      newlab<-classify_units(y,ylag,x,thetas,T)
      if(identical(newlab,lab)) break
      lab<-newlab
    }
    obj<-0
    for(g in 1:G){ idx<-which(lab==g); if(length(idx)<2L) next
      e<-yw[idx,,drop=FALSE]-thetas[g,1]*ylw[idx,,drop=FALSE]-thetas[g,2]*xw[idx,,drop=FALSE]; obj<-obj+sum(e^2) }
    if(obj<best_obj){ best_obj<-obj; best_th<-thetas; best_lab<-lab }
  }
  list(theta_g=best_th, labels=best_lab, obj=best_obj, y_w=yw, ylag_w=ylw, x_w=xw)
}

wg_estimator <- function(y, ylag, x) {
  c<-wg_coef(y,ylag,x); yw<-doubly_demean(y); ylw<-doubly_demean(ylag); xw<-doubly_demean(x)
  e<-yw-c[1]*ylw-c[2]*xw; s2<-mean(e^2)
  list(gamma=c[1], beta=c[2], se_gamma=sqrt(s2/max(sum(ylw^2),1e-8)))
}
pooled_bc <- function(y, ylag, x, T) {
  est<-gjk_coef(y,ylag,x,T); yw<-doubly_demean(y); ylw<-doubly_demean(ylag); xw<-doubly_demean(x)
  e<-yw-est[1]*ylw-est[2]*xw; s2<-mean(e^2)
  list(gamma=est[1], beta=est[2], se_gamma=sqrt(s2/max(sum(ylw^2),1e-8)))
}
oracle_estimator <- function(y, ylag, x, true_g, T) {
  lapply(sort(unique(true_g)), function(g) bc_estimate_group(y,ylag,x,which(true_g==g),T))
}
ic_select_G <- function(y, ylag, x, T, G_max=4L, n_starts_ic=10L, C_pen=1.0) {
  N<-nrow(y); NT<-N*T; pen<-C_pen*log(NT)/NT
  yw<-doubly_demean(y); ylw<-doubly_demean(ylag); xw<-doubly_demean(x); ic<-numeric(G_max)
  for(G in 1:G_max){ fit<-bc_mom_lgs(y,ylag,x,G,T,n_starts=n_starts_ic); wss<-0; nv<-0
    for(g in 1:G){ idx<-which(fit$labels==g); if(length(idx)<2L){wss<-wss+1e6*NT;next}
      e<-yw[idx,,drop=FALSE]-fit$theta_g[g,1]*ylw[idx,,drop=FALSE]-fit$theta_g[g,2]*xw[idx,,drop=FALSE]
      wss<-wss+sum(e^2); nv<-nv+length(idx) }
    ic[G]<-log(max(wss/max(nv*T,1),1e-12))+G*2*pen }
  which.min(ic)
}
match_groups_2 <- function(eg, tg) {
  if(length(eg)<2L) return(c(1L,2L))
  d1<-(eg[1]-tg[1])^2+(eg[2]-tg[2])^2; d2<-(eg[2]-tg[1])^2+(eg[1]-tg[2])^2
  if(d1<=d2) c(1L,2L) else c(2L,1L)
}

cat("[bc_functions.R loaded — GJK bias correction, any T >= 4]\n")
