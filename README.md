# Codes_PTSR_CompStat

Reproducible R code, dataset, simulation outputs, LaTeX tables, and figures for the paper:

> Prass, T. S., Pumi, G., Taufemback, C. G., & Carlos, J. H. (2025). *Positive time series regression models: theoretical and computational aspects*. **Computational Statistics**, 40(3), 1185–1215. https://doi.org/10.1007/s00180-024-01531-z

Implements the Positive Time Series Regression (PTSR) package examples, Monte Carlo simulation study (under correct specification and distributional misspecification), São Paulo daily temperature application, and Supplementary Material density figures using the [PTSR](https://CRAN.R-project.org/package=PTSR) package.

> **Status:** All package-example, simulation, application, and Supplementary Material scripts (`00` through `04`), pre-computed outputs, LaTeX tables, and figures have been reviewed and verified.

Run the scripts from the repository root. Parallel scripts define `n_cores` near the top (capped at `min(7L, detectCores() - 1L)`); adjust it to match your machine.

---

## Scripts

Pre-computed simulation and application outputs are already included in `results/`, so the heavy scripts (`02 - MC_simulation.R` and `03 - application_estimation.R`) only need to be run if you wish to regenerate the full experiments from scratch.

| File | Description |
|---|---|
| `00 - functions.R` | Shared helper functions sourced by scripts `01` through `04` (Beta-Prime, Gamma, and Log-Normal CDFs for quantile residuals, five normality tests, MAE/MSE/MAPE metrics, two-stage `Nelder-Mead`/`L-BFGS-B` estimator, sequential one-step-ahead forecaster, and Monte Carlo scenario runner). Not meant to be run on its own. |
| `01 - package_examples.R` | Runs the Section 3 `PTSR` package examples (`ptsr.sim()` with user-defined $`g_2(x) = \log(\log(x+1))`$ producing `figures/InvGauss.pdf` — **Figure 1** — and the Section 3.2 Chi-squared `ptsr.fit()` / `summary()` examples) and computes the simulated $`Y_t`$ and $`\mu_t`$ ranges across 1,000 replications (`results/dgp_ranges.csv`). |
| `02 - MC_simulation.R` | Runs the Section 4 Monte Carlo simulation study (Beta-Prime, Gamma, and Log-Normal DGPs from **Table 1**, $`n = 1{,}652`$, $`1{,}319`$ in-sample, $`h = 333`$ out-of-sample, $`1{,}000`$ replications, fitting all three conditional distributions to each simulated series). Saves `results/Results_BP.RData`, `results/Results_G.RData`, and `results/Results_LN.RData`. |
| `02 - MC_tables_figures.R` | Reads `results/Results_BP.RData`, `results/Results_G.RData`, and `results/Results_LN.RData` and generates `tables/table1_mc_dgp.tex` (**Table 1**), `tables/table2_mc_results.tex` (**Table 2**), and `figures/density.pdf` (**Figure 2**). |
| `03 - application_estimation.R` | Fits all 294 candidate PTSR models (3 conditional distributions $`\times`$ 2 `link2` choices $`\times`$ $`p, q \in \{0, \dots, 6\}`$) on the São Paulo daily temperature series (`data/clima_sp.csv`, $`1{,}319`$ in-sample, $`h = 333`$ out-of-sample), evaluates Ljung-Box, wild-bootstrap Martingale difference (AVR), and quantile-residual normality diagnostics, and computes in-sample, $`h`$-step-ahead, and sequential one-step-ahead forecasts. Saves `results/Results_Application_2024.RData`. |
| `03 - application_tables_figures.R` | Reads `data/clima_sp.csv` and `results/Results_Application_2024.RData`, generates `figures/ts.pdf` (**Figure 3**), prints the Section 5.3 diagnostic filtering summary, produces `tables/table3_application_models.tex` (**Table 3**), and fits/caches the three featured models (`results/application_table4_fits.rds`) to generate `tables/table4_application_params.tex` (**Table 4**). |
| `04 - supplementary_densities.R` | Generates all nine reparameterized conditional density figures from the Supplementary Material in `figures/supplementary/` (`Beta-Prime.pdf`, `F.pdf`, `F-v2.pdf`, `Gama.pdf`, `Inv-Gauss.pdf`, `Log-Logis.pdf`, `Log-Normal.pdf`, `Qui-Quad.pdf`, and `Rayleigh.pdf`). |

### Functions in `00 - functions.R`

| Function | Description |
|---|---|
| `p.betap()`, `p.gamma()`, `p.logNorm()` | CDFs for the Beta-Prime, Gamma, and Log-Normal distributions in mean-dispersion $`(\mu, \varphi)`$ parameterization, used to compute quantile residuals $`e_t^{(q)} = \Phi^{-1}(F(Y_t \mid \hat\mu_t, \hat\varphi))`$. |
| `norm.test()` | Runs Shapiro-Wilk (`SW`), Anderson-Darling (`AD`), Cramér-von Mises (`CVM`), Lilliefors/Kolmogorov-Smirnov (`KS`), and Shapiro-Francia (`SF`) normality tests on quantile residuals. |
| `calc_mae()`, `calc_mse()`, `calc_mape()` | Computes MAE, MSE, and MAPE (dividing by observed values `obs`). |
| `fit_ptsr_dual()` | Two-stage estimation routine (`Nelder-Mead` warm start followed by `L-BFGS-B` with $`\varphi > 0`$) with automatic fallback if either optimizer fails. |
| `forecast_one_step()` | Computes sequential $`h`$ one-step-ahead forecasts by cumulatively appending each realized observation $`Y_{f+i}`$, conditional mean forecast, residual, and covariate row to the fitted `ptsr` object. |
| `get_mc_dgp()`, `run_mc_scenario()` | Returns Section 4 DGP specifications (**Table 1**) and runs parallel Monte Carlo replications for a chosen DGP (`"BP"`, `"G"`, or `"LN"`). |

---

## Data and Results

| Path | Description |
|---|---|
| `data/clima_sp.csv` | Daily average temperature (in °C) collected at the Mirante de Santana station (code A701, São Paulo, Brazil) from 23/05/2017 to 29/11/2021 ($`n = 1{,}652`$; source: INMET, <https://mapas.inmet.gov.br/>). First 1,319 days used for estimation; last 333 days (01/01/2021 – 29/11/2021) held out for out-of-sample forecasting. |
| `results/dgp_ranges.csv` | Min, median, and max ranges of simulated $`Y_t`$ and $`\mu_t`$ across 1,000 replications of each Section 4 DGP. |
| `results/Results_BP.RData`, `Results_G.RData`, `Results_LN.RData` | Pre-computed Section 4 Monte Carlo outputs (3,000 rows each: 1,000 replications $`\times`$ 3 fitted conditional distributions) with corrected `MAPE (in)` and sequential one-step-ahead metrics (`out-1`). |
| `results/Results_Application_2024.RData` | Pre-computed Section 5 application results across all 294 candidate models with corrected `MAPE (in)` and sequential one-step-ahead metrics (`out-1`). |
| `results/application_table4_fits.rds` | Cached coefficient summary matrices for the three featured models reported in **Table 4** (`BP(1,1)` identity, `G(4,5)` log, `LN(3,0)` log). |
| `tables/` | Generated LaTeX tables for the main text (`table1_mc_dgp.tex`, `table2_mc_results.tex`, `table3_application_models.tex`, `table4_application_params.tex`). |
| `figures/` | Generated PDF figures for the main text (`InvGauss.pdf`, `density.pdf`, `ts.pdf`) and Supplementary Material (`figures/supplementary/*.pdf`). |

---

## Requirements

- **R** (`>= 4.0`)
- **[PTSR](https://CRAN.R-project.org/package=PTSR)** (Prass, Carlos, & Taufemback, 2025; tested with `0.1.3`)
- **CRAN packages:**

```r
install.packages(c(
  "PTSR", "extraDistr",
  "foreach", "doParallel", "doRNG",
  "nortest", "vrtest",
  "ggplot2", "ggh4x", "scales"
))
```

> **Reproducibility note:** The scripts in this repository were refactored and standardized for publication (including parallel execution and removal of external `MLmetrics`/`rstudioapi` dependencies). Two coding corrections were applied relative to the published manuscript tables:
> - **Sequential one-step-ahead forecasts (`MAPE/MAE/MSE out-1`):** in the one-step-ahead forecasting loop printed in Section 4.2 of the published paper, `fit_temp$series <- c(yt, ynew[ih])` kept `length(fit_temp$series)` fixed at $`f + 1`$ instead of growing cumulatively. This repository fixes that line to `fit_temp$series <- c(fit_temp$series, ynew[ih])` (`forecast_one_step()` in `00 - functions.R`), and the pre-computed `results/*.RData` files and Tables 2–3 report the resulting corrected `out-1` metrics (recomputed exactly from the saved replication seeds and estimated parameters). Under this correction, sequential one-step-ahead MAPEs improve across all well-specified and stable scenarios and align closely with in-sample MAPEs; replications with explosive (`Inf`/`NaN` or `> 9999`) out-of-sample MAPEs are excluded when summarizing Table 2 (leaving 995 valid replications for Beta-Prime, 988 for Gamma, and 1,000 for Log-Normal), and minor fourth-decimal rank changes occur among the best models in Table 3.
> - **In-sample MAPE (`MAPE in`):** in-sample MAPE is now computed dividing by the observed series $`Y_t`$ rather than fitted values $`\hat\mu_t`$, yielding slight differences relative to the printed `MAPE (in)` rows in Tables 2–3.
>
> All diagnostic test counts, `MAPE (out-h)` values, and main conclusions of the paper remain unchanged (minor numerical differences in the 13-parameter Gamma(4, 5) model in Table 4 reflect optimizer path sensitivity across R versions).

---

## Citation

If you use this code or the `PTSR` package in your work, please cite:

```bibtex
@article{prass2025ptsr,
  author  = {Prass, Taiane Schaedler and Pumi, Guilherme and Taufemback, Cleiton Guollo and Carlos, Jonas Hendler},
  title   = {Positive time series regression models: theoretical and computational aspects},
  journal = {Computational Statistics},
  year    = {2025},
  volume  = {40},
  number  = {3},
  pages   = {1185--1215},
  doi     = {10.1007/s00180-024-01531-z}
}
```
