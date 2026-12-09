# ==============================================================================
# 02 - MC_simulation.R
# Section 4 (Table 2): Monte Carlo simulation study evaluating partial maximum
# likelihood estimation, prediction (in-sample, h-step-ahead, and sequential
# one-step-ahead), and quantile residual normality tests under correct
# specification and distributional misspecification across three DGPs:
#   - Beta-Prime (BP): p = 1, q = 1, link2 = "identity"
#   - Gamma (G):       p = 4, q = 5, link2 = "log"
#   - Log-Normal (LN): p = 3, q = 0, link2 = "log"
#
# Settings: n = 1652 (1319 in-sample, h = 333 out-of-sample), burn = 100,
#           n_rep = 1000 replications per DGP, fitted with BP, G, and LN.
#
# Outputs: results/Results_BP.RData, results/Results_G.RData, results/Results_LN.RData
# Pre-computed outputs are already included in results/; run this script only if
# you wish to regenerate the full Monte Carlo experiments from scratch.
# ==============================================================================

suppressPackageStartupMessages({
  library(PTSR)
  library(foreach)
  library(doParallel)
  library(nortest)
  library(extraDistr)
})

source("00 - functions.R")

dir.create("results", showWarnings = FALSE, recursive = TRUE)

# ------------------------------------------------------------------------------
# Simulation settings
# ------------------------------------------------------------------------------
n_cores          <- 7L # Number of CPU cores for parallel execution (or max(1L, parallel::detectCores() - 1L))
# Optional CLI override: Rscript "02 - MC_simulation.R" [n_cores]
args <- commandArgs(trailingOnly = TRUE)
if (length(args) >= 1L && nzchar(args[1L])) {
  n_cores <- max(1L, min(as.integer(args[1L]), parallel::detectCores()))
}
n_rep            <- 1000L
scenarios_to_run <- c("BP", "G", "LN")

for (dc in scenarios_to_run) {
  cat(sprintf("\n=== Running Monte Carlo scenario: %s (n_rep = %d, %d cores) ===\n",
              dc, n_rep, n_cores))
  t0 <- Sys.time()
  result <- run_mc_scenario(
    dist_code = dc,
    n_rep     = n_rep,
    n         = 1652L,
    burn      = 100L,
    h         = 333L,
    n_cores   = n_cores
  )
  out_file <- file.path("results", paste0("Results_", dc, ".RData"))
  save(result, file = out_file)
  cat(sprintf("Saved %s (%d rows) in %.1f minutes.\n",
              out_file, nrow(result),
              as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
