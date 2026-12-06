# ==============================================================================
# 04 - supplementary_densities.R
# Supplementary Material: Reparameterized conditional probability density
# functions for all eight distributions implemented in the `PTSR` package:
#   - figures/supplementary/Beta-Prime.pdf (mu = 2.5, varphi in {0.5,1,2,10,50})
#   - figures/supplementary/F.pdf          (mu = 1.5, varphi in {0.5,1,2,5,50})
#   - figures/supplementary/F-v2.pdf       (mu = 2.5, varphi in {0.5,1,2,5,50})
#   - figures/supplementary/Gama.pdf       (mu = 2.5, varphi in {0.5,1,2,15,30})
#   - figures/supplementary/Inv-Gauss.pdf  (mu = 2.5, varphi in {0.01,0.5,1,2,3})
#   - figures/supplementary/Log-Logis.pdf  (mu = 2.5, varphi in {1.3,2,3,5,10})
#   - figures/supplementary/Log-Normal.pdf (mu = 2.5, varphi in {0.16,0.2,0.5,1,1.5})
#   - figures/supplementary/Qui-Quad.pdf   (mu in {0.5,1,2,5,10})
#   - figures/supplementary/Rayleigh.pdf   (mu in {0.8,1,2,5,10})
# ==============================================================================

suppressPackageStartupMessages(library(PTSR))

out_dir <- file.path("figures", "supplementary")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# Colorblind-friendly 5-curve palette matching the Supplementary Material figures
pal5 <- c("#000000", "#DF536B", "#61D04F", "#2297E6", "#28E2E5")

plot_2par_density <- function(file_name, ddist, mu, varphis, xmax, ymax = NULL,
                              x_min = 1e-4, n_grid = 2000L) {
  x_grid <- seq(x_min, xmax, length.out = n_grid)
  # Plot from largest to smallest varphi so legend order matches the manuscript
  v_ord <- rev(sort(varphis))
  ys <- lapply(v_ord, function(vp) ddist(x_grid, mu = mu, varphi = vp))
  if (is.null(ymax)) {
    finite_y <- unlist(lapply(ys, function(v) v[is.finite(v)]))
    ymax <- min(max(finite_y) * 1.05, 5)
  }

  pdf(file.path(out_dir, file_name), width = 9, height = 4.5)
  par(mar = c(3, 3.5, 1, 1))
  plot(x_grid, ys[[1L]], type = "l", col = pal5[1L], lwd = 2, las = 1,
       xlim = c(0, xmax), ylim = c(0, ymax), xlab = "", ylab = "")
  for (k in 2:length(v_ord)) {
    lines(x_grid, ys[[k]], col = pal5[k], lwd = 2)
  }
  leg_labels <- as.expression(lapply(v_ord, function(v) bquote(varphi == .(v))))
  legend("topright", legend = leg_labels, col = pal5[seq_along(v_ord)],
         lwd = 2, bty = "n", cex = 1.1)
  dev.off()
}

plot_1par_density <- function(file_name, ddist, mus, xmax, ymax = NULL,
                              x_min = 1e-4, n_grid = 2000L) {
  x_grid <- seq(x_min, xmax, length.out = n_grid)
  ys <- lapply(mus, function(m) ddist(x_grid, mu = m))
  if (is.null(ymax)) {
    finite_y <- unlist(lapply(ys, function(v) v[is.finite(v)]))
    ymax <- min(max(finite_y) * 1.05, 2)
  }

  pdf(file.path(out_dir, file_name), width = 9, height = 4.5)
  par(mar = c(3, 3.5, 1, 1))
  plot(x_grid, ys[[1L]], type = "l", col = pal5[1L], lwd = 2, las = 1,
       xlim = c(0, xmax), ylim = c(0, ymax), xlab = "", ylab = "")
  for (k in 2:length(mus)) {
    lines(x_grid, ys[[k]], col = pal5[k], lwd = 2)
  }
  leg_labels <- as.expression(lapply(mus, function(m) bquote(mu == .(m))))
  legend("topright", legend = leg_labels, col = pal5[seq_along(mus)],
         lwd = 2, bty = "n", cex = 1.1)
  dev.off()
}

# Two-parameter distributions
plot_2par_density("Beta-Prime.pdf", d.betap,    mu = 2.5, varphis = c(0.5, 1, 2, 10, 50),     xmax = 8,  ymax = 1.05)
plot_2par_density("F.pdf",          d.F,        mu = 1.5, varphis = c(0.5, 1, 2, 5, 50),      xmax = 8,  ymax = 1.05)
plot_2par_density("F-v2.pdf",       d.F,        mu = 2.5, varphis = c(0.5, 1, 2, 5, 50),      xmax = 8,  ymax = 1.05)
plot_2par_density("Gama.pdf",       d.gamma,    mu = 2.5, varphis = c(0.5, 1, 2, 15, 30),     xmax = 8,  ymax = 1.05)
plot_2par_density("Inv-Gauss.pdf",  d.invGauss, mu = 2.5, varphis = c(0.01, 0.5, 1, 2, 3),    xmax = 8,  ymax = 1.25)
plot_2par_density("Log-Logis.pdf",  d.logLogis, mu = 2.5, varphis = c(1.3, 2, 3, 5, 10),      xmax = 8,  ymax = 1.10)
plot_2par_density("Log-Normal.pdf", d.logNorm,  mu = 2.5, varphis = c(0.16, 0.2, 0.5, 1, 1.5),xmax = 8,  ymax = 1.05)

# One-parameter distributions
plot_1par_density("Qui-Quad.pdf",   d.chi,      mus = c(0.5, 1, 2, 5, 10), xmax = 15, ymax = 1.05)
plot_1par_density("Rayleigh.pdf",   d.ray,      mus = c(0.8, 1, 2, 5, 10), xmax = 15, ymax = 1.05)

cat("Saved all 9 Supplementary Material density plots in", out_dir, "\n")
