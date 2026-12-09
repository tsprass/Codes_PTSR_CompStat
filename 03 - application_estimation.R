# ==============================================================================
# 03 - application_estimation.R
# Section 5 (Real Data Application — Sao Paulo daily average temperature):
# Fits all 294 PTSR models (3 conditional distributions x 2 link2 options x
# 7 AR orders p in 0..6 x 7 MA orders q in 0..6) on the first 1,319 daily
# observations of `data/clima_sp.csv` (May 2017 - Dec 2020), runs residual
# diagnostics (Ljung-Box, wild-bootstrap Martingale difference tests, quantile
# residual normality tests), and computes in-sample, h-step-ahead, and
# sequential one-step-ahead forecasts over the h = 333 hold-out days (2021).
#
# Output: results/Results_Application_2024.RData
# Pre-computed output is already included in results/; run this script only if
# you wish to refit all 294 models from scratch.
# ==============================================================================

suppressPackageStartupMessages({
  library(PTSR)
  library(foreach)
  library(doParallel)
  library(doRNG)
  library(nortest)
  library(vrtest)
  library(extraDistr)
})

source("00 - functions.R")

dir.create("results", showWarnings = FALSE, recursive = TRUE)

# ------------------------------------------------------------------------------
# 1. Load data and construct seasonal harmonic covariates
# ------------------------------------------------------------------------------
n_cores <- 7L # Number of CPU cores for parallel execution (or max(1L, parallel::detectCores() - 1L))
# Optional CLI override: Rscript "03 - application_estimation.R" [n_cores]
args <- commandArgs(trailingOnly = TRUE)
if (length(args) >= 1L && nzchar(args[1L])) {
  n_cores <- max(1L, min(as.integer(args[1L]), parallel::detectCores()))
}

data <- read.table("data/clima_sp.csv", header = TRUE, sep = ",")
h    <- 333L
n    <- nrow(data)
f    <- n - h
yt   <- data[seq_len(f), 2L]
ynew <- data[(f + 1L):n, 2L]

t_seq <- seq_len(n)
xreg_complete <- cbind(cos(2 * pi * t_seq / 365), sin(2 * pi * t_seq / 365))
xreg <- xreg_complete[seq_len(f), , drop = FALSE]
xnew <- xreg_complete[(f + 1L):n, , drop = FALSE]

# ------------------------------------------------------------------------------
# 2. Build full 294-model grid (3 distributions x 7 p x 7 q x 2 link2)
# ------------------------------------------------------------------------------
grid <- expand.grid(
  link2 = c("log", "identity"),
  q     = 0:6,
  p     = 0:6,
  dist  = c("BP", "G", "LN"),
  stringsAsFactors = FALSE
)
grid <- grid[, c("dist", "p", "q", "link2")]

ddist_map   <- list(BP = d.betap, G = d.gamma, LN = d.logNorm)
pdist_map   <- list(BP = p.betap, G = p.gamma, LN = p.logNorm)
varphi0_map <- c(BP = 60, G = 60, LN = 0.0003)

on_error_row <- function(dn, l2, p_val, q_val, nelder_err, lbfgs_err) {
  data.frame(
    dist = dn, link1 = "log", link2 = l2, p = p_val, q = q_val,
    coeff_max_pval = NA_real_,
    SW = NA_real_, AD = NA_real_, CVM = NA_real_, KS = NA_real_, SF = NA_real_,
    LjungBox_pval_20 = NA_real_, LjungBox_pval_40 = NA_real_,
    Mgl_Mammen = NA_real_, Mgl_Rademacher = NA_real_, Mgl_Normal = NA_real_,
    MAE_IN = NA_real_, MSE_IN = NA_real_, MAPE_IN = NA_real_,
    MAE_OUT_hstep = NA_real_, MSE_OUT_hstep = NA_real_, MAPE_OUT_hstep = NA_real_,
    MAE_OUT_h_1step = NA_real_, MSE_OUT_h_1step = NA_real_, MAPE_OUT_h_1step = NA_real_,
    neval_Nelder = NA_real_, conv_Nelder = NA_integer_, Nelder.error = nelder_err,
    neval_LBFGSB = NA_real_, conv_LBFGSB = NA_integer_, LBFGS.error = lbfgs_err,
    aic = NA_real_, bic = NA_real_, hq = NA_real_, ll = NA_real_, unit_root = NA,
    stringsAsFactors = FALSE
  )
}

# ------------------------------------------------------------------------------
# 3. Fit all 294 models in parallel (doRNG for wild-bootstrap AVR tests)
# ------------------------------------------------------------------------------
cl <- parallel::makeCluster(n_cores)
doParallel::registerDoParallel(cl)
on.exit(parallel::stopCluster(cl), add = TRUE)

set.seed(2024)
t_start <- Sys.time()
cat(sprintf("Fitting %d PTSR models across %d cores...\n", nrow(grid), n_cores))

result <- foreach(
  idx = seq_len(nrow(grid)),
  .combine  = rbind,
  .packages = c("PTSR", "nortest", "vrtest", "extraDistr")
) %dorng% {
  dn    <- grid$dist[idx]
  p_val <- grid$p[idx]
  q_val <- grid$q[idx]
  l2    <- grid$link2[idx]

  est <- fit_ptsr_dual(
    yt = yt, xreg = xreg, p = p_val, q = q_val,
    ddist = ddist_map[[dn]], link1 = "log", link2 = l2,
    varphi0 = varphi0_map[[dn]], fit.alpha = TRUE, maxit = 5000L
  )

  if (is.null(est$fit)) {
    return(on_error_row(dn, l2, p_val, q_val, est$nelder_error, est$lbfgs_error))
  }

  fit <- est$fit
  sm  <- suppressWarnings(summary(fit))

  cf_max_pval <- NA_real_
  ru  <- NA
  aic <- bic <- hq <- ll <- NA_real_

  if (!inherits(sm, "matrix")) {
    pv <- sm$coefficients[, 4L]
    if ("varphi" %in% names(pv) && !is.na(pv["varphi"])) {
      pv <- pv[-length(pv)]
    }
    cf_max_pval <- max(pv)

    ru <- FALSE
    if (p_val > 0L) {
      offset <- 1L + ncol(xreg)
      cf_ar  <- sm$coefficients[(offset + 1L):(offset + p_val), 1L]
      ru     <- min(abs(polyroot(c(1, -cf_ar)))) > 1
    }
    aic <- sm$aic
    bic <- sm$bic
    hq  <- sm$hq
    ll  <- sm$loglik
  }

  # Residual diagnostics
  rs2 <- residuals(fit)
  bt20 <- Box.test(rs2, lag = 20L, type = "Ljung-Box", fitdf = 0L)$p.value
  bt40 <- Box.test(rs2, lag = 40L, type = "Ljung-Box", fitdf = 0L)$p.value

  mgl_mam <- vrtest::AutoBoot.test(rs2, 500L, wild = "Mammen",     prob = c(0.025, 0.975))$pval
  mgl_rad <- vrtest::AutoBoot.test(rs2, 500L, wild = "Rademacher", prob = c(0.025, 0.975))$pval
  mgl_nor <- vrtest::AutoBoot.test(rs2, 500L, wild = "Normal",     prob = c(0.025, 0.975))$pval

  # Quantile residuals normality tests
  varphi_hat <- fit$coefficients[length(fit$coefficients)]
  resq <- qnorm(pdist_map[[dn]](yt, mu = fit$fitted.values, varphi = varphi_hat))
  nt   <- norm.test(resq[is.finite(resq)])

  # Out-of-sample forecasts (h-step-ahead and sequential 1-step-ahead)
  yhat_h <- predict(fit, nnew = h, newdata = xnew)$forecast
  yhat_1 <- forecast_one_step(fit, ynew = ynew, xnew = xnew)

  data.frame(
    dist             = dn,
    link1            = "log",
    link2            = l2,
    p                = p_val,
    q                = q_val,
    coeff_max_pval   = cf_max_pval,
    nt,
    LjungBox_pval_20 = bt20,
    LjungBox_pval_40 = bt40,
    Mgl_Mammen       = mgl_mam,
    Mgl_Rademacher   = mgl_rad,
    Mgl_Normal       = mgl_nor,
    MAE_IN           = calc_mae(yt, fit$fitted.values),
    MSE_IN           = calc_mse(yt, fit$fitted.values),
    MAPE_IN          = calc_mape(yt, fit$fitted.values),
    MAE_OUT_hstep    = calc_mae(ynew, yhat_h),
    MSE_OUT_hstep    = calc_mse(ynew, yhat_h),
    MAPE_OUT_hstep   = calc_mape(ynew, yhat_h),
    MAE_OUT_h_1step  = calc_mae(ynew, yhat_1),
    MSE_OUT_h_1step  = calc_mse(ynew, yhat_1),
    MAPE_OUT_h_1step = calc_mape(ynew, yhat_1),
    neval_Nelder     = if (!is.null(est$fit1)) est$fit1$optim$counts[1L] else NA_real_,
    conv_Nelder      = if (!is.null(est$fit1)) est$fit1$optim$convergence else NA_integer_,
    Nelder.error     = est$nelder_error,
    neval_LBFGSB     = if (!is.null(est$fit2)) est$fit2$optim$counts[1L] else NA_real_,
    conv_LBFGSB      = if (!is.null(est$fit2)) est$fit2$optim$convergence else NA_integer_,
    LBFGS.error      = est$lbfgs_error,
    aic              = aic,
    bic              = bic,
    hq               = hq,
    ll               = ll,
    unit_root        = ru,
    stringsAsFactors = FALSE
  )
}

rownames(result) <- NULL
save(result, file = "results/Results_Application_2024.RData")
cat(sprintf("Saved results/Results_Application_2024.RData (%d rows) in %.1f minutes.\n",
            nrow(result), as.numeric(difftime(Sys.time(), t_start, units = "mins"))))
