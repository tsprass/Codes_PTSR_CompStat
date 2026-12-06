# ==============================================================================
# 02 - MC_tables_figures.R
# Reads pre-computed Section 4 Monte Carlo outputs in `results/`
# (`Results_BP.RData`, `Results_G.RData`, `Results_LN.RData`) and generates:
#   - tables/table1_mc_dgp.tex     (Table 1: DGP parameters and link functions)
#   - tables/table2_mc_results.tex (Table 2: estimates, MAPEs, and KS-test rates)
#   - figures/density.pdf          (Figure 2: simulated vs fitted densities)
# ==============================================================================

suppressPackageStartupMessages({
  library(PTSR)
  library(ggplot2)
  library(ggh4x)
})

source("00 - functions.R")

dir.create("tables",  showWarnings = FALSE, recursive = TRUE)
dir.create("figures", showWarnings = FALSE, recursive = TRUE)

# ------------------------------------------------------------------------------
# 1. Load Monte Carlo results and filter explosive replications
#    (replications with non-finite MAPE or MAPE > 9999 in any fitted model)
# ------------------------------------------------------------------------------
load_clean_mc <- function(dist_code) {
  e <- new.env()
  load(file.path("results", paste0("Results_", dist_code, ".RData")), envir = e)
  res <- e$result
  bad_reps <- unique(res$rep[
    !is.finite(res$MAPE_IN)         | res$MAPE_IN         > 9999 |
    !is.finite(res$MAPE_OUT_hstep)  | res$MAPE_OUT_hstep  > 9999 |
    !is.finite(res$MAPE_OUT_h_1step)| res$MAPE_OUT_h_1step > 9999
  ])
  clean <- res[!(res$rep %in% bad_reps), , drop = FALSE]
  list(data = clean, n_valid = nrow(clean) / 3L, n_excluded = length(bad_reps))
}

mc_bp <- load_clean_mc("BP")
mc_g  <- load_clean_mc("G")
mc_ln <- load_clean_mc("LN")

cat(sprintf("Valid replications: BP = %d (excl %d) | G = %d (excl %d) | LN = %d (excl %d)\n",
            mc_bp$n_valid, mc_bp$n_excluded,
            mc_g$n_valid,  mc_g$n_excluded,
            mc_ln$n_valid, mc_ln$n_excluded))

# ------------------------------------------------------------------------------
# 2. Generate Table 1 (DGP parameter specification)
# ------------------------------------------------------------------------------
dgp_bp <- get_mc_dgp("BP")
dgp_g  <- get_mc_dgp("G")
dgp_ln <- get_mc_dgp("LN")

fmt_opt <- function(v) if (is.null(v) || is.na(v)) "--" else sprintf("%.4f", v)

par_labels <- c(
  "$\\alpha$", "$\\beta_1$", "$\\beta_2$",
  "$\\phi_1$", "$\\phi_2$", "$\\phi_3$", "$\\phi_4$",
  "$\\theta_1$", "$\\theta_2$", "$\\theta_3$", "$\\theta_4$", "$\\theta_5$",
  "$\\varphi$"
)
t1_vals <- list(
  BP = c(dgp_bp$alpha, dgp_bp$beta, dgp_bp$phi, NA, NA, NA,
         dgp_bp$theta, NA, NA, NA, NA, dgp_bp$varphi),
  G  = c(dgp_g$alpha,  dgp_g$beta,  dgp_g$phi,
         dgp_g$theta, dgp_g$varphi),
  LN = c(dgp_ln$alpha, dgp_ln$beta, dgp_ln$phi, NA,
         NA, NA, NA, NA, NA, dgp_ln$varphi)
)

t1_lines <- c(
  "\\begin{table}[htbp]",
  "\\centering",
  "\\caption{Parameter values, link functions ($g_1$ and $g_2$), and conditional distributions used in the Section~4 Monte Carlo simulation study.}",
  "\\label{tab:mc_dgp}",
  "\\begin{tabular}{crrr}",
  "\\toprule",
  "Parameter & Beta-Prime & Gamma & Log-Normal \\\\",
  "\\midrule"
)
for (i in seq_along(par_labels)) {
  t1_lines <- c(
    t1_lines,
    sprintf("%s & %s & %s & %s \\\\",
            par_labels[i],
            fmt_opt(t1_vals$BP[i]), fmt_opt(t1_vals$G[i]), fmt_opt(t1_vals$LN[i]))
  )
}
t1_lines <- c(
  t1_lines,
  "\\midrule",
  "$g_1$ & $\\log$ & $\\log$ & $\\log$ \\\\",
  "$g_2$ & identity & $\\log$ & $\\log$ \\\\",
  "\\bottomrule",
  "\\end{tabular}",
  "\\end{table}"
)
writeLines(t1_lines, "tables/table1_mc_dgp.tex")
cat("Saved tables/table1_mc_dgp.tex\n")

# ------------------------------------------------------------------------------
# 3. Generate Table 2 (Simulation results: estimates, MAPEs, and KS-test)
# ------------------------------------------------------------------------------
col_map <- list(
  BP = c("alpha", "beta1", "beta2", "phi", NA, NA, NA,
         "theta", NA, NA, NA, NA, "varphi"),
  G  = c("alpha", "beta1", "beta2", paste0("phi", 1:4),
         paste0("theta", 1:5), "varphi"),
  LN = c("alpha", "beta1", "beta2", paste0("phi", 1:3), NA,
         rep(NA, 5), "varphi")
)
mc_list <- list(BP = mc_bp$data, G = mc_g$data, LN = mc_ln$data)

get_stat_cell <- function(df_dgp, fit_dist, col_name, fn) {
  if (is.na(col_name)) return("")
  vals <- df_dgp[df_dgp$dist == fit_dist, col_name]
  sprintf("%.4f", fn(vals))
}

t2_lines <- c(
  "\\begin{table}[htbp]",
  "\\centering",
  "\\caption{Monte Carlo simulation results (mean and standard deviation in parentheses) for each data-generating conditional distribution (CD) and each fitted distribution.}",
  "\\label{tab:mc_results}",
  "\\resizebox{\\textwidth}{!}{%",
  "\\begin{tabular}{c|cccc|cccc|cccc}",
  "\\toprule",
  "CD & \\multicolumn{4}{c|}{Beta-Prime (BP)} & \\multicolumn{4}{c|}{Gamma (G)} & \\multicolumn{4}{c}{Log-Normal (LN)} \\\\",
  "Parameter & True & BP & G & LN & True & BP & G & LN & True & BP & G & LN \\\\",
  "\\midrule"
)

for (i in seq_along(par_labels)) {
  m_cells <- character(0)
  s_cells <- character(0)
  for (dc in c("BP", "G", "LN")) {
    cn <- col_map[[dc]][i]
    tv <- t1_vals[[dc]][i]
    m_cells <- c(m_cells, if (is.na(tv)) "" else sprintf("%.4f", tv))
    s_cells <- c(s_cells, "")
    for (fd in c("BP", "G", "LN")) {
      m_cells <- c(m_cells, get_stat_cell(mc_list[[dc]], fd, cn, mean))
      sd_str  <- get_stat_cell(mc_list[[dc]], fd, cn, sd)
      s_cells <- c(s_cells, if (nzchar(sd_str)) paste0("(", sd_str, ")") else "")
    }
  }
  t2_lines <- c(
    t2_lines,
    paste(c(par_labels[i], m_cells), collapse = " & ") |> paste0(" \\\\"),
    paste(c("", s_cells), collapse = " & ") |> paste0(" \\\\")
  )
}

t2_lines <- c(t2_lines, "\\midrule")

metric_rows <- list(
  list(label = "MAPE (in)",     col = "MAPE_IN",          fn = mean),
  list(label = "MAPE (out-$h$)", col = "MAPE_OUT_hstep",   fn = mean),
  list(label = "MAPE (out-1)",  col = "MAPE_OUT_h_1step", fn = mean),
  list(label = "KS-test",       col = "KS",               fn = function(x) mean(x > 0.05))
)
for (mr in metric_rows) {
  cells <- character(0)
  for (dc in c("BP", "G", "LN")) {
    cells <- c(cells, "")
    for (fd in c("BP", "G", "LN")) {
      vals <- mc_list[[dc]][mc_list[[dc]]$dist == fd, mr$col]
      cells <- c(cells, sprintf("%.4f", mr$fn(vals)))
    }
  }
  if (mr$label == "KS-test") t2_lines <- c(t2_lines, "\\midrule")
  t2_lines <- c(t2_lines, paste(c(mr$label, cells), collapse = " & ") |> paste0(" \\\\"))
}

t2_lines <- c(
  t2_lines,
  "\\bottomrule",
  "\\end{tabular}%",
  "}",
  "\\end{table}"
)
writeLines(t2_lines, "tables/table2_mc_results.tex")
cat("Saved tables/table2_mc_results.tex\n")

# ------------------------------------------------------------------------------
# 4. Generate Figure 2 (density.pdf: simulated vs fitted density curves)
# ------------------------------------------------------------------------------
build_density_df <- function(mus, varphis, ndist, ddists, simu) {
  blocks <- list()
  for (mu in mus) {
    x_grid <- seq(mu * 0.2, mu * 1.80, length.out = 5000L)
    for (i in seq_along(ndist)) {
      blocks[[length(blocks) + 1L]] <- data.frame(
        mu   = paste("mean =", mu),
        x    = x_grid,
        dist = ndist[i],
        dens = ddists[[i]](x_grid, mu = mu, varphi = varphis[i]),
        simu = simu,
        stringsAsFactors = FALSE
      )
    }
  }
  df <- do.call(rbind, blocks)
  df$mu <- factor(df$mu, levels = paste("mean =", mus))
  df
}

mean_phi <- function(df_dgp, fit_dist) mean(df_dgp$varphi[df_dgp$dist == fit_dist])

mus <- c(0.5, 10, 30, 150)

df_bp <- build_density_df(
  mus     = mus,
  varphis = c(dgp_bp$varphi, mean_phi(mc_bp$data, "BP"),
              mean_phi(mc_bp$data, "G"), mean_phi(mc_bp$data, "LN")),
  ndist   = c("Beta-Prime (Simulated)", "Beta-Prime (Fitted)",
              "Gamma (Fitted)", "Log-Normal (Fitted)"),
  ddists  = list(d.betap, d.betap, d.gamma, d.logNorm),
  simu    = "BP"
)
df_g <- build_density_df(
  mus     = mus,
  varphis = c(dgp_g$varphi, mean_phi(mc_g$data, "BP"),
              mean_phi(mc_g$data, "G"), mean_phi(mc_g$data, "LN")),
  ndist   = c("Gamma (Simulated)", "Beta-Prime (Fitted)",
              "Gamma (Fitted)", "Log-Normal (Fitted)"),
  ddists  = list(d.gamma, d.betap, d.gamma, d.logNorm),
  simu    = "G"
)
df_ln <- build_density_df(
  mus     = mus,
  varphis = c(dgp_ln$varphi, mean_phi(mc_ln$data, "BP"),
              mean_phi(mc_ln$data, "G"), mean_phi(mc_ln$data, "LN")),
  ndist   = c("Log-Normal (Simulated)", "Beta-Prime (Fitted)",
              "Gamma (Fitted)", "Log-Normal (Fitted)"),
  ddists  = list(d.logNorm, d.betap, d.gamma, d.logNorm),
  simu    = "LN"
)

ndist_levels <- c(
  "Beta-Prime (Simulated)", "Gamma (Simulated)", "Log-Normal (Simulated)",
  "Beta-Prime (Fitted)", "Gamma (Fitted)", "Log-Normal (Fitted)"
)
df_all <- rbind(df_bp, df_g, df_ln)
df_all$dist <- factor(df_all$dist, levels = ndist_levels)
df_all$simu <- factor(df_all$simu, levels = c("BP", "G", "LN"))

my_colors <- c(
  "Beta-Prime (Simulated)" = "#f9791e",
  "Gamma (Simulated)"      = "#666666",
  "Log-Normal (Simulated)" = "#5e35b1",
  "Beta-Prime (Fitted)"    = "#A6761D",
  "Gamma (Fitted)"         = "#66A61E",
  "Log-Normal (Fitted)"    = "#3d98d3"
)

p_dens <- ggplot(df_all, aes(x = x, y = dens, colour = dist)) +
  geom_line() +
  xlab("") +
  ylab("") +
  ggh4x::facet_grid2(simu ~ mu, scales = "free", independent = "all") +
  theme_bw() +
  theme(
    legend.position = "top",
    legend.text     = element_text(size = rel(1))
  ) +
  scale_colour_manual(name = "Distribution", values = my_colors) +
  guides(colour = guide_legend(title = "", nrow = 1,
                               override.aes = list(linewidth = 2, alpha = 1)))

pdf("figures/density.pdf", width = 12, height = 8)
print(p_dens)
dev.off()
cat("Saved figures/density.pdf\n")
