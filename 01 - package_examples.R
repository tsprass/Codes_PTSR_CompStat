# ==============================================================================
# 01 - package_examples.R
# Section 3 (Package PTSR examples) and Section 4.3 (simulated DGP ranges):
#   1. Generates Figure 1 (`figures/InvGauss.pdf`): simulated Inverse Gaussian
#      PTSR series Y_t and conditional means mu_t under no covariates, I_X = 0,
#      and I_X = 1, using user-defined link g2(x) = log(log(x + 1)).
#   2. Runs the Section 3.2 Chi-squared `ptsr.fit()` examples (full p = 2 model
#      and lag-specific `arlag = 2` model) and prints their summaries.
#   3. Computes min/median/max ranges of simulated Y_t and mu_t across 1,000
#      replications of the Section 4 DGPs (BP, G, LN), saving `results/dgp_ranges.csv`.
# ==============================================================================

suppressPackageStartupMessages(library(PTSR))

source("00 - functions.R")

dir.create("figures", showWarnings = FALSE, recursive = TRUE)
dir.create("results", showWarnings = FALSE, recursive = TRUE)

# ------------------------------------------------------------------------------
# 1. Section 3.1 — Example ptsr.sim() and Figure 1 (InvGauss.pdf)
# ------------------------------------------------------------------------------
t_seq <- seq_len(1752L)
xreg  <- cbind(cos(2 * pi * t_seq / 365), sin(2 * pi * t_seq / 365))

# User-defined link function g2
g2 <- function(x) log(log(x + 1))

# Case 1: no covariates
m1 <- ptsr.sim(
  n = 1652L, burn = 100L, varphi = 2, alpha = -2, beta = NULL,
  phi = 0.25, theta = 0.35, seed = 2022L,
  rdist = r.invGauss, link1 = "log", g2 = g2
)
# Case 2: covariates excluded from the AR sum (I_X = 0)
m2 <- ptsr.sim(
  n = 1652L, burn = 100L, xreg = xreg, xregar = FALSE, varphi = 2, alpha = -2,
  beta = c(-0.35, -0.65), phi = 0.25, theta = 0.35, seed = 2022L,
  rdist = r.invGauss, link1 = "log", g2 = g2
)
# Case 3: covariates included in the AR sum (I_X = 1)
m3 <- ptsr.sim(
  n = 1652L, burn = 100L, xreg = xreg, xregar = TRUE, varphi = 2, alpha = -2,
  beta = c(-0.35, -0.65), phi = 0.25, theta = 0.35, seed = 2022L,
  rdist = r.invGauss, link1 = "log", g2 = g2
)

pdf("figures/InvGauss.pdf", width = 12, height = 6)
par(mfrow = c(2, 3), mar = c(2.5, 4, 1, 1))
plot.ts(m1$yt,  ylab = "", xlab = "", main = "", las = 1)
plot.ts(m2$yt,  ylab = "", xlab = "", main = "", las = 1)
plot.ts(m3$yt,  ylab = "", xlab = "", main = "", las = 1)
plot.ts(m1$mut, col = "red", ylab = "", xlab = "", main = "", las = 1)
plot.ts(m2$mut, col = "red", ylab = "", xlab = "", main = "", las = 1)
plot.ts(m3$mut, col = "red", ylab = "", xlab = "", main = "", las = 1)
dev.off()
cat("Saved figures/InvGauss.pdf\n\n")

# ------------------------------------------------------------------------------
# 2. Section 3.2 — Example ptsr.fit() and summary.ptsr() (Chi-squared AR(2))
# ------------------------------------------------------------------------------
m_chi <- ptsr.sim(
  n = 1000L, burn = 100L, alpha = 5, phi = c(0, -0.3),
  seed = 1929L, rdist = r.chi, link1 = "log", link2 = "log"
)

cat("=== Full AR(2) Chi-squared fit (f1) ===\n")
f1 <- ptsr.fit(
  start = c(0, 0, 0), yt = m_chi$yt, fit.alpha = TRUE, p = 2L, q = 0L,
  ddist = d.chi, link1 = "log1", link2 = "log",
  method = "Nelder-Mead", control = list(maxit = 1000L)
)
print(summary(f1))

cat("\n=== Lag-specific arlag = 2 Chi-squared fit (f2) ===\n")
f2 <- ptsr.fit(
  start = c(0, 0), yt = m_chi$yt, fit.alpha = TRUE, p = 2L, q = 0L,
  arlag = 2L, ddist = d.chi, link1 = "log1", link2 = "log",
  method = "Nelder-Mead", control = list(maxit = 1000L)
)
print(summary(f2))

# ------------------------------------------------------------------------------
# 3. Section 4.3 — Simulated ranges of Y_t and mu_t across 1,000 DGP paths
# ------------------------------------------------------------------------------
n_rep <- 1000L
burn  <- 100L
n_sim <- 1652L
xreg_all <- cbind(cos(2 * pi * seq_len(n_sim + burn) / 365),
                  sin(2 * pi * seq_len(n_sim + burn) / 365))

range_rows <- list()
for (dc in c("BP", "G", "LN")) {
  dgp <- get_mc_dgp(dc)
  rg_mat <- matrix(NA_real_, nrow = n_rep, ncol = 4L)
  colnames(rg_mat) <- c("min_y", "max_y", "min_mu", "max_mu")
  r <- 0L
  cnt <- 0L
  while (cnt < n_rep) {
    r <- r + 1L
    md <- suppressWarnings(try(
      ptsr.sim(
        n = n_sim, burn = burn, xreg = xreg_all, xregar = TRUE,
        varphi = dgp$varphi, alpha = dgp$alpha, beta = dgp$beta,
        phi = dgp$phi, theta = dgp$theta, seed = 2022L + r,
        rdist = dgp$rdist, link1 = "log", link2 = dgp$link2
      ),
      silent = TRUE
    ))
    if (!inherits(md, "try-error")) {
      cnt <- cnt + 1L
      rg_mat[cnt, ] <- c(range(md$yt), range(md$mut))
    }
  }
  range_rows[[dc]] <- data.frame(
    dist = dc,
    stat = c("min", "median", "max"),
    rbind(
      apply(rg_mat, 2L, min),
      apply(rg_mat, 2L, median),
      apply(rg_mat, 2L, max)
    ),
    row.names = NULL
  )
}

dgp_ranges <- do.call(rbind, range_rows)
rownames(dgp_ranges) <- NULL
write.csv(dgp_ranges, "results/dgp_ranges.csv", row.names = FALSE, quote = FALSE)
cat("\n=== Simulated Y_t and mu_t ranges across 1,000 replications ===\n")
print(dgp_ranges, row.names = FALSE)
cat("Saved results/dgp_ranges.csv\n")
