# ==============================================================================
# 00 - functions.R
# Shared helper functions for:
#   Prass, T. S., Pumi, G., Taufemback, C. G., & Carlos, J. H. (2025).
#   "Positive time series regression models: theoretical and computational
#   aspects." Computational Statistics, 40(3), 1185-1215.
#   https://doi.org/10.1007/s00180-024-01531-z
#
# Not meant to be run on its own; sourced by scripts 01 through 04.
# ==============================================================================

# ------------------------------------------------------------------------------
# Cumulative distribution functions (mean-dispersion parameterization)
# Used to compute quantile residuals e_t^(q) = Phi^{-1}(F(Y_t | mu_t, varphi))
# ------------------------------------------------------------------------------

#' CDF of the Beta-Prime distribution parameterized by mean `mu` and `varphi`.
p.betap <- function(q, mu, varphi) {
  shape1 <- mu * varphi
  shape2 <- varphi + 1
  extraDistr::pbetapr(q = q, shape1 = shape1, shape2 = shape2, scale = 1)
}

#' CDF of the Gamma distribution parameterized by mean `mu` and `varphi`.
p.gamma <- function(q, mu, varphi) {
  stats::pgamma(q = q, shape = varphi, rate = varphi / mu)
}

#' CDF of the Log-Normal distribution parameterized by mean `mu` and `varphi`.
p.logNorm <- function(q, mu, varphi) {
  stats::plnorm(q = q, meanlog = log(mu) - varphi^2 / 2, sdlog = varphi)
}

# ------------------------------------------------------------------------------
# Goodness-of-fit and forecast accuracy helpers
# ------------------------------------------------------------------------------

#' Five normality tests on quantile residuals (SW, AD, CVM, KS/Lilliefors, SF).
norm.test <- function(x) {
  data.frame(
    SW  = stats::shapiro.test(x)$p.value,
    AD  = nortest::ad.test(x)$p.value,
    CVM = nortest::cvm.test(x)$p.value,
    KS  = nortest::lillie.test(x)$p.value,
    SF  = nortest::sf.test(x)$p.value
  )
}

#' Mean Absolute Error (MAE).
calc_mae <- function(obs, pred) {
  mean(abs(obs - pred))
}

#' Mean Squared Error (MSE).
calc_mse <- function(obs, pred) {
  mean((obs - pred)^2)
}

#' Mean Absolute Percentage Error (MAPE), dividing by observed values `obs`.
calc_mape <- function(obs, pred) {
  mean(abs((obs - pred) / obs))
}

# ------------------------------------------------------------------------------
# Model estimation and forecasting helpers
# ------------------------------------------------------------------------------

#' Two-stage PTSR estimation (Nelder-Mead warm start followed by L-BFGS-B).
#'
#' Initializes `varphi` according to the conditional distribution (`60` for
#' Beta-Prime/Gamma, `0.0003` for Log-Normal), runs `Nelder-Mead` (`maxit`),
#' and refines the solution with `L-BFGS-B` enforcing `varphi > 0`. Falls back
#' to whichever optimizer succeeds if the other raises an error.
fit_ptsr_dual <- function(yt, xreg, p, q, ddist, link1 = "log", link2 = "log",
                          varphi0 = 60, fit.alpha = TRUE, maxit = 5000L) {
  arlag <- if (p > 0L) seq_len(p) else NULL
  malag <- if (q > 0L) seq_len(q) else NULL

  start <- c(
    alpha  = if (fit.alpha) 1 else NULL,
    beta   = if (!is.null(xreg)) rep(0, ncol(as.matrix(xreg))) else NULL,
    phi    = if (p > 0L) rep(0, p) else NULL,
    theta  = if (q > 0L) rep(0, q) else NULL,
    varphi = varphi0
  )
  lower <- c(rep(-Inf, length(start) - 1L), 0)
  upper <- rep(Inf, length(start))

  fit1 <- suppressWarnings(try(
    PTSR::ptsr.fit(
      start = start, yt = yt, xreg = xreg, fit.alpha = fit.alpha,
      p = p, q = q, arlag = arlag, malag = malag,
      ddist = ddist, link1 = link1, link2 = link2,
      method = "Nelder-Mead", control = list(maxit = maxit)
    ),
    silent = TRUE
  ))
  nelder_err <- inherits(fit1, "try-error")
  start2 <- if (!nelder_err) stats::coefficients(fit1) else start

  fit2 <- suppressWarnings(try(
    PTSR::ptsr.fit(
      start = start2, yt = yt, xreg = xreg, fit.alpha = fit.alpha,
      p = p, q = q, arlag = arlag, malag = malag,
      ddist = ddist, link1 = link1, link2 = link2,
      method = "L-BFGS-B", control = list(maxit = maxit),
      lower = lower, upper = upper
    ),
    silent = TRUE
  ))
  lbfgs_err <- inherits(fit2, "try-error")

  fit <- if (!lbfgs_err) fit2 else if (!nelder_err) fit1 else NULL

  list(
    fit          = fit,
    fit1         = if (!nelder_err) fit1 else NULL,
    fit2         = if (!lbfgs_err)  fit2 else NULL,
    nelder_error = nelder_err,
    lbfgs_error  = lbfgs_err,
    start        = start
  )
}

#' Compute `h` sequential one-step-ahead forecasts by appending each realized
#' observation `ynew[ih]`, conditional mean forecast, residual, and covariate
#' row to a copy of the fitted `ptsr` object.
forecast_one_step <- function(fit, ynew, xnew) {
  h <- length(ynew)
  fit_temp <- fit
  yhat_1 <- numeric(h)
  for (ih in seq_len(h)) {
    pp <- stats::predict(fit_temp, nnew = 1L, newdata = matrix(xnew[ih, ], nrow = 1L))
    fit_temp$series        <- c(fit_temp$series, ynew[ih])
    fit_temp$fitted.values <- c(fit_temp$fitted.values, pp$forecast[1L])
    fit_temp$residuals     <- c(fit_temp$residuals, ynew[ih] - pp$forecast[1L])
    fit_temp$xreg          <- rbind(fit_temp$xreg, xnew[ih, ])
    yhat_1[ih]             <- pp$forecast[1L]
  }
  yhat_1
}

# ------------------------------------------------------------------------------
# Monte Carlo scenario configurations (Section 4, Table 1)
# ------------------------------------------------------------------------------

#' Return true DGP specifications for Section 4 ("BP", "G", or "LN").
get_mc_dgp <- function(dist_code) {
  switch(
    dist_code,
    BP = list(
      code   = "BP",
      rdist  = PTSR::r.betap,
      link2  = "identity",
      alpha  = 2.4496,
      beta   = c(-0.0354, -0.0601),
      phi    = 0.0274,
      theta  = 0.0229,
      varphi = 154.9584,
      p      = 1L,
      q      = 1L,
      pcols  = c("alpha", "beta1", "beta2", "phi", "theta", "varphi")
    ),
    G = list(
      code   = "G",
      rdist  = PTSR::r.gamma,
      link2  = "log",
      alpha  = 0.4538,
      beta   = c(-0.0682, -0.0900),
      phi    = c(1.1121, -0.4303, 0.3695, -0.2008),
      theta  = c(-0.0052, -0.0062, -0.0140, -0.0040, 0.0045),
      varphi = 74.0205,
      p      = 4L,
      q      = 5L,
      pcols  = c("alpha", "beta1", "beta2", paste0("phi", 1:4), paste0("theta", 1:5), "varphi")
    ),
    LN = list(
      code   = "LN",
      rdist  = PTSR::r.logNorm,
      link2  = "log",
      alpha  = 0.9381,
      beta   = c(-0.0726, -0.1132),
      phi    = c(1.0057, -0.4555, 0.1397),
      theta  = NULL,
      varphi = 0.0882,
      p      = 3L,
      q      = 0L,
      pcols  = c("alpha", "beta1", "beta2", paste0("phi", 1:3), "varphi")
    ),
    stop("Unknown dist_code: ", dist_code)
  )
}

#' Run a single Section 4 Monte Carlo scenario ("BP", "G", or "LN") for `n_rep`
#' valid replications, fitting BP, G, and LN to each simulated series.
run_mc_scenario <- function(dist_code, n_rep = 1000L, n = 1652L, burn = 100L,
                            h = 333L, seed_offset = 2022L, n_cores = 3L,
                            maxit = 5000L) {
  dgp <- get_mc_dgp(dist_code)
  f <- n - h
  t_seq <- seq_len(n + burn)
  xreg_all <- cbind(cos(2 * pi * t_seq / 365), sin(2 * pi * t_seq / 365))
  xreg <- xreg_all[(burn + 1L):(burn + f), , drop = FALSE]
  xnew <- xreg_all[(burn + f + 1L):(burn + n), , drop = FALSE]

  dists   <- list(BP = PTSR::d.betap, G = PTSR::d.gamma, LN = PTSR::d.logNorm)
  p_dists <- list(BP = p.betap,       G = p.gamma,       LN = p.logNorm)
  varphi0 <- c(BP = 60, G = 60, LN = 0.0003)
  dnames  <- names(dists)

  cl <- parallel::makeCluster(n_cores)
  doParallel::registerDoParallel(cl)
  on.exit(parallel::stopCluster(cl), add = TRUE)

  result <- NULL
  r <- 0L
  count <- 0L

  while (count < n_rep) {
    # Dispatch a batch of candidate seeds in parallel to keep workers saturated
    needed <- n_rep - count
    batch_sz <- min(max(needed, n_cores), n_cores * 4L)
    r_batch <- seq.int(r + 1L, length.out = batch_sz)
    r <- r + batch_sz

    batch_out <- foreach::foreach(
      r_val = r_batch,
      .packages = c("PTSR", "nortest", "extraDistr"),
      .export   = c("fit_ptsr_dual", "forecast_one_step", "norm.test",
                    "calc_mae", "calc_mse", "calc_mape",
                    "p.betap", "p.gamma", "p.logNorm")
    ) %dopar% {
      sim <- suppressWarnings(try(
        PTSR::ptsr.sim(
          n = n, burn = burn, xreg = xreg_all, xregar = TRUE,
          varphi = dgp$varphi, alpha = dgp$alpha, beta = dgp$beta,
          phi = dgp$phi, theta = dgp$theta, seed = seed_offset + r_val,
          rdist = dgp$rdist, link1 = "log", link2 = dgp$link2
        ),
        silent = TRUE
      ))
      if (inherits(sim, "try-error")) return(NULL)

      yt   <- sim$yt[seq_len(f)]
      ynew <- sim$yt[(f + 1L):n]

      rows_list <- lapply(dnames, function(dn) {
        est <- fit_ptsr_dual(
          yt = yt, xreg = xreg, p = dgp$p, q = dgp$q,
          ddist = dists[[dn]], link1 = "log", link2 = dgp$link2,
          varphi0 = varphi0[[dn]], fit.alpha = TRUE, maxit = maxit
        )
        if (is.null(est$fit)) return(NULL)

        fit <- est$fit
        yhat_h <- stats::predict(fit, nnew = h, newdata = xnew)$forecast
        yhat_1 <- forecast_one_step(fit, ynew = ynew, xnew = xnew)

        coef_vec <- stats::coefficients(fit)
        names(coef_vec) <- dgp$pcols

        resq <- stats::qnorm(
          p_dists[[dn]](yt, mu = fit$fitted.values, varphi = coef_vec[length(coef_vec)])
        )
        nt <- norm.test(resq[is.finite(resq)])

        meta <- data.frame(
          rep              = r_val,
          dist             = dn,
          nt,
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
          stringsAsFactors = FALSE
        )
        cbind(meta, as.data.frame(t(coef_vec)))
      })

      if (any(vapply(rows_list, is.null, logical(1L)))) return(NULL)
      blk <- do.call(rbind, rows_list)
      mape_vals <- unlist(blk[, c("MAPE_IN", "MAPE_OUT_hstep", "MAPE_OUT_h_1step")])
      if (any(!is.finite(mape_vals))) return(NULL)
      blk
    }

    for (blk in batch_out) {
      if (!is.null(blk) && count < n_rep) {
        result <- rbind(result, blk)
        count <- count + 1L
      }
    }
  }

  rownames(result) <- NULL
  result
}
