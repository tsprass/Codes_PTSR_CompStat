# ==============================================================================
# 03 - application_tables_figures.R
# Reads `data/clima_sp.csv` and `results/Results_Application_2024.RData` and
# generates all Section 5 outputs:
#   - figures/ts.pdf                       (Figure 3: Sao Paulo temperature)
#   - tables/table3_application_models.tex (Table 3: best selected models)
#   - tables/table4_application_params.tex (Table 4: parameter estimates of the
#                                           3 models used in the MC study)
#   - results/application_table4_fits.rds  (cached fits of the 3 Table 4 models)
# ==============================================================================

suppressPackageStartupMessages({
  library(PTSR)
  library(ggplot2)
  library(scales)
  library(foreach)
  library(doParallel)
})

source("00 - functions.R")

dir.create("figures", showWarnings = FALSE, recursive = TRUE)
dir.create("tables",  showWarnings = FALSE, recursive = TRUE)
dir.create("results", showWarnings = FALSE, recursive = TRUE)

n_cores <- 7L # Number of CPU cores for parallel execution (or max(1L, parallel::detectCores() - 1L))
# Optional CLI override: Rscript "03 - application_tables_figures.R" [n_cores]
args <- commandArgs(trailingOnly = TRUE)
if (length(args) >= 1L && nzchar(args[1L])) {
  n_cores <- max(1L, min(as.integer(args[1L]), parallel::detectCores()))
}

# ------------------------------------------------------------------------------
# 1. Load data and generate Figure 3 (ts.pdf)
# ------------------------------------------------------------------------------
data <- read.table("data/clima_sp.csv", header = TRUE, sep = ",")
data$Date <- as.Date(data$Date, format = "%d/%m/%Y")

p_ts <- ggplot(data, aes(x = Date, y = Temp)) +
  geom_line() +
  scale_x_date(labels = date_format("%Y-%m-%d"), date_breaks = "3 months") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, vjust = 0.5)) +
  xlab("") +
  ylab("Temperature (°C)")

pdf("figures/ts.pdf", width = 15, height = 4.5)
print(p_ts)
dev.off()
cat("Saved figures/ts.pdf\n\n")

# ------------------------------------------------------------------------------
# 2. Filter candidate models and print Section 5.3 diagnostic counts
# ------------------------------------------------------------------------------
load("results/Results_Application_2024.RData")

fail_lb  <- (result$LjungBox_pval_20 < 0.05) | (result$LjungBox_pval_40 < 0.05)
fail_mgl <- (result$Mgl_Mammen < 0.05) | (result$Mgl_Rademacher < 0.05) |
            (result$Mgl_Normal < 0.05)
sig_all  <- result$coeff_max_pval < 0.05

num_cols <- c("MAE_IN", "MSE_IN", "MAPE_IN",
              "MAE_OUT_hstep", "MSE_OUT_hstep", "MAPE_OUT_hstep",
              "MAE_OUT_h_1step", "MSE_OUT_h_1step", "MAPE_OUT_h_1step",
              "aic", "bic", "hq", "ll")
ok_num <- apply(result[, num_cols], 1L, function(z) all(is.finite(z)))

cand <- result[!fail_lb & !fail_mgl & sig_all & ok_num &
               (result$p == 0L | result$unit_root == TRUE), , drop = FALSE]

cat("=== Section 5.3 diagnostic filtering summary ===\n")
cat(sprintf("Total fitted models:           %d\n", nrow(result)))
cat(sprintf("Failed KS normality test:      %d (max p-value = %.4f)\n",
            sum(result$KS <= 0.05, na.rm = TRUE), max(result$KS, na.rm = TRUE)))
cat(sprintf("Failed Ljung-Box (20 or 40):   %d\n", sum(fail_lb, na.rm = TRUE)))
cat(sprintf("Failed Martingale AVR test:    %d\n", sum(fail_mgl, na.rm = TRUE)))
cat(sprintf("All parameters significant:    %d\n", sum(sig_all, na.rm = TRUE)))
cat(sprintf("Passed sig + LB + Martingale:  %d\n", sum(!fail_lb & !fail_mgl & sig_all, na.rm = TRUE)))
cat(sprintf("Final valid candidates:        %d\n\n", nrow(cand)))

# ------------------------------------------------------------------------------
# 3. Generate Table 3 (best out-h, out-1, and in-sample models per distribution)
# ------------------------------------------------------------------------------
sel_rows <- list()
for (dn in c("BP", "G", "LN")) {
  sub <- cand[cand$dist == dn, , drop = FALSE]
  idx <- c(
    which.min(sub$MAPE_OUT_hstep),
    which.min(sub$MAPE_OUT_h_1step),
    which.min(sub$MAPE_IN)
  )
  sel_rows[[dn]] <- sub[idx, , drop = FALSE]
}
tab3 <- do.call(rbind, sel_rows)
rownames(tab3) <- NULL

fmt4 <- function(x) sprintf("%.4f", x)
fmt1 <- function(x) sprintf("%.1f", x)
fmt_p <- function(x) ifelse(x < 0.0001, "$<$0.0001", sprintf("%.4f", x))

# Bold the minimum MAPE (including ties) within each 3-column distribution block
bold_block_min <- function(vals) {
  out <- fmt4(vals)
  for (b in 0:2) {
    idx <- (3L * b + 1L):(3L * b + 3L)
    m_val <- min(vals[idx])
    ties <- idx[abs(vals[idx] - m_val) < 1e-12]
    out[ties] <- paste0("\\textbf{", out[ties], "}")
  }
  out
}

t3_lines <- c(
  "\\begin{table}[htbp]",
  "\\centering",
  "\\caption{Statistics for the final selected models per conditional distribution (columns within each distribution correspond to the best model in MAPE out-$h$, MAPE out-1, and MAPE in-sample, respectively).}",
  "\\label{tab:application_models}",
  "\\resizebox{\\textwidth}{!}{%",
  "\\begin{tabular}{l|ccc|ccc|ccc}",
  "\\toprule",
  "Distribution & \\multicolumn{3}{c|}{Beta-Prime} & \\multicolumn{3}{c|}{Gamma} & \\multicolumn{3}{c}{Log-Normal} \\\\",
  "\\midrule",
  paste(c("$g_1$", tab3$link1), collapse = " & ") |> paste0(" \\\\"),
  paste(c("$g_2$", tab3$link2), collapse = " & ") |> paste0(" \\\\"),
  paste(c("$p$", tab3$p), collapse = " & ") |> paste0(" \\\\"),
  paste(c("$q$", tab3$q), collapse = " & ") |> paste0(" \\\\"),
  "\\midrule",
  paste(c("$p$-value", fmt_p(tab3$coeff_max_pval)), collapse = " & ") |> paste0(" \\\\"),
  paste(c("Ljung-Box (20)", fmt4(tab3$LjungBox_pval_20)), collapse = " & ") |> paste0(" \\\\"),
  paste(c("Ljung-Box (40)", fmt4(tab3$LjungBox_pval_40)), collapse = " & ") |> paste0(" \\\\"),
  paste(c("Martingale (Mammen)", fmt4(tab3$Mgl_Mammen)), collapse = " & ") |> paste0(" \\\\"),
  paste(c("Martingale (Rademacher)", fmt4(tab3$Mgl_Rademacher)), collapse = " & ") |> paste0(" \\\\"),
  paste(c("Martingale (Normal)", fmt4(tab3$Mgl_Normal)), collapse = " & ") |> paste0(" \\\\"),
  paste(c("MAE (in)", fmt4(tab3$MAE_IN)), collapse = " & ") |> paste0(" \\\\"),
  paste(c("MSE (in)", fmt4(tab3$MSE_IN)), collapse = " & ") |> paste0(" \\\\"),
  paste(c("MAPE (in)", bold_block_min(tab3$MAPE_IN)), collapse = " & ") |> paste0(" \\\\"),
  paste(c("MAE (out-$h$)", fmt4(tab3$MAE_OUT_hstep)), collapse = " & ") |> paste0(" \\\\"),
  paste(c("MSE (out-$h$)", fmt4(tab3$MSE_OUT_hstep)), collapse = " & ") |> paste0(" \\\\"),
  paste(c("MAPE (out-$h$)", bold_block_min(tab3$MAPE_OUT_hstep)), collapse = " & ") |> paste0(" \\\\"),
  paste(c("MAE (out-1)", fmt4(tab3$MAE_OUT_h_1step)), collapse = " & ") |> paste0(" \\\\"),
  paste(c("MSE (out-1)", fmt4(tab3$MSE_OUT_h_1step)), collapse = " & ") |> paste0(" \\\\"),
  paste(c("MAPE (out-1)", bold_block_min(tab3$MAPE_OUT_h_1step)), collapse = " & ") |> paste0(" \\\\"),
  paste(c("AIC", fmt1(tab3$aic)), collapse = " & ") |> paste0(" \\\\"),
  paste(c("BIC", fmt1(tab3$bic)), collapse = " & ") |> paste0(" \\\\"),
  paste(c("HQ", fmt1(tab3$hq)), collapse = " & ") |> paste0(" \\\\"),
  paste(c("Log-likelihood", fmt1(tab3$ll)), collapse = " & ") |> paste0(" \\\\"),
  "\\bottomrule",
  "\\end{tabular}%",
  "}",
  "\\end{table}"
)
writeLines(t3_lines, "tables/table3_application_models.tex")
cat("Saved tables/table3_application_models.tex\n")

# ------------------------------------------------------------------------------
# 4. Generate Table 4 (parameter estimates & SEs for the 3 featured models)
#    BP(1,1) identity, G(4,5) log, LN(3,0) log
# ------------------------------------------------------------------------------
cache_file <- "results/application_table4_fits.rds"

if (file.exists(cache_file)) {
  t4_fits <- readRDS(cache_file)
  cat("Loaded cached Table 4 model fits from", cache_file, "\n")
} else {
  h_app <- 333L
  n_app <- nrow(data)
  f_app <- n_app - h_app
  yt_app   <- data[seq_len(f_app), 2L]
  t_seq    <- seq_len(n_app)
  xreg_app <- cbind(cos(2 * pi * t_seq / 365), sin(2 * pi * t_seq / 365))[seq_len(f_app), ]

  t4_specs <- list(
    BP = list(ddist = d.betap,   p = 1L, q = 1L, link2 = "identity", varphi0 = 60),
    G  = list(ddist = d.gamma,   p = 4L, q = 5L, link2 = "log",      varphi0 = 60),
    LN = list(ddist = d.logNorm, p = 3L, q = 0L, link2 = "log",      varphi0 = 0.0003)
  )

  n_cl <- min(n_cores, length(t4_specs))
  cl <- parallel::makeCluster(n_cl)
  doParallel::registerDoParallel(cl)
  on.exit(parallel::stopCluster(cl), add = TRUE)

  cat(sprintf("Fitting the 3 Table 4 models in parallel (%d cores)...\n", n_cl))
  t4_list <- foreach(
    nm = names(t4_specs),
    .packages = "PTSR"
  ) %dopar% {
    sp <- t4_specs[[nm]]
    est <- fit_ptsr_dual(
      yt = yt_app, xreg = xreg_app, p = sp$p, q = sp$q,
      ddist = sp$ddist, link1 = "log", link2 = sp$link2,
      varphi0 = sp$varphi0, fit.alpha = TRUE, maxit = 5000L
    )
    summary(est$fit)$coefficients
  }
  names(t4_list) <- names(t4_specs)
  t4_fits <- t4_list
  saveRDS(t4_fits, cache_file)
  cat("Saved", cache_file, "\n")
}

par_keys <- c(
  "alpha", "beta(1)", "beta(2)",
  "ar(1)", "ar(2)", "ar(3)", "ar(4)",
  "ma(1)", "ma(2)", "ma(3)", "ma(4)", "ma(5)",
  "varphi"
)
par_tex <- c(
  "$\\alpha$", "$\\beta_1$", "$\\beta_2$",
  "$\\phi_1$", "$\\phi_2$", "$\\phi_3$", "$\\phi_4$",
  "$\\theta_1$", "$\\theta_2$", "$\\theta_3$", "$\\theta_4$", "$\\theta_5$",
  "$\\varphi$"
)

get_est_se <- function(mat, key) {
  if (!(key %in% rownames(mat))) return(c("--", "--"))
  est_s <- sprintf("%.4f", mat[key, 1L])
  se_v  <- mat[key, 2L]
  se_s  <- if (se_v < 0.0001) "$<$0.0001" else sprintf("%.4f", se_v)
  c(est_s, se_s)
}

t4_lines <- c(
  "\\begin{table}[htbp]",
  "\\centering",
  "\\caption{Parameter estimates and standard errors for the three featured models selected from Table~\\ref{tab:application_models} (also used as DGPs in Section~4).}",
  "\\label{tab:application_params}",
  "\\begin{tabular}{c|rc|rc|rc}",
  "\\toprule",
  "Parameter & \\multicolumn{2}{c|}{Beta-Prime} & \\multicolumn{2}{c|}{Gamma} & \\multicolumn{2}{c}{Log-Normal} \\\\",
  " & Estimate & SE & Estimate & SE & Estimate & SE \\\\",
  "\\midrule"
)
for (i in seq_along(par_keys)) {
  bp_c <- get_est_se(t4_fits$BP, par_keys[i])
  g_c  <- get_est_se(t4_fits$G,  par_keys[i])
  ln_c <- get_est_se(t4_fits$LN, par_keys[i])
  t4_lines <- c(
    t4_lines,
    paste(c(par_tex[i], bp_c, g_c, ln_c), collapse = " & ") |> paste0(" \\\\")
  )
}
t4_lines <- c(
  t4_lines,
  "\\midrule",
  "$g_1$ & \\multicolumn{2}{c|}{$\\log$} & \\multicolumn{2}{c|}{$\\log$} & \\multicolumn{2}{c}{$\\log$} \\\\",
  "$g_2$ & \\multicolumn{2}{c|}{identity} & \\multicolumn{2}{c|}{$\\log$} & \\multicolumn{2}{c}{$\\log$} \\\\",
  "\\bottomrule",
  "\\end{tabular}",
  "\\end{table}"
)
writeLines(t4_lines, "tables/table4_application_params.tex")
cat("Saved tables/table4_application_params.tex\n")
