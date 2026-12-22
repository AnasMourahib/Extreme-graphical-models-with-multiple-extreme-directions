# ============================================================
# Empirical extremal correlation chi_ij(q) for selected pairs,
# with pointwise 95% bootstrap confidence bands (dotted lines),
# on the GARCH residuals of the training period (garch_2021).
#
# Requires: empirical_chi_matrix() (your helper)
# ============================================================

source("case_study/R/compute_empirical_extremal_correlations.R")
source("case_study/R/embed_fonts.R")   # embed_fonts(): fonts stored in the PDF

garch_2021 <- readRDS("case_study/data/garch_2021.rds")
Z <- garch_2021$Z

# ---- chi curve + bootstrap band for one pair ------------------
# Days are resampled individually with replacement, as for the mixture HR
# forest, since the GARCH residuals are approximately independent over time.
chi_curve <- function(Z, i, j,
                      q_grid = seq(0.80, 0.99, by = 0.0025),
                      B = 200, level = 0.95, seed = 1) {
  X <- as.matrix(zoo::coredata(Z[, c(i, j)]))   # all training days
  n <- nrow(X)
  chi_q <- function(M) vapply(q_grid, function(q) empirical_chi_matrix(M, q)[1, 2], numeric(1))
  
  est <- chi_q(X)
  
  set.seed(seed)
  # sapply, not replicate: replicate() substitutes its own argument 'n' (= B)
  # into the expression, so 'n' there would be B and not nrow(X).
  boot <- sapply(seq_len(B), function(b) {
    idx <- sample.int(n, n, replace = TRUE)
    chi_q(X[idx, , drop = FALSE])
  })
  alpha <- (1 - level) / 2
  data.frame(q = q_grid, chi = est,
             lower = apply(boot, 1, quantile, alpha),
             upper = apply(boot, 1, quantile, 1 - alpha),
             n = n)
}

# ---- one panel --------------------------------------------------
plot_chi_panel <- function(curves, main, cols = c("black", "#D55E00"),
                           pchs = c(1, 2), labels = NULL, ylim = c(0, 1),
                           show_indep = FALSE) {
  q <- curves[[1]]$q
  plot(NA, xlim = range(q), ylim = ylim, las = 1,
       xlab = "q", ylab = expression(hat(chi)(q)), main = main)
  if (show_indep) lines(q, 1 - q, lty = 2, col = "grey50")   # independence: chi(q) = 1 - q
  for (k in seq_along(curves)) {
    cc <- curves[[k]]
    points(cc$q, cc$chi, pch = pchs[k], col = cols[k], cex = 0.7)
    lines(cc$q, cc$lower, lty = 3, col = cols[k])
    lines(cc$q, cc$upper, lty = 3, col = cols[k])
  }
  if (!is.null(labels))
    legend("topright", legend = labels, pch = pchs[seq_along(curves)],
           col = cols[seq_along(curves)], bty = "n", cex = 0.9)
}

# ---- compute the three panels -----------------------------------
c_sp_tlt    <- chi_curve(Z, "SP500",  "Treasury")
c_biib_tlt  <- chi_curve(Z, "BIIB",   "Treasury")
c_xle_nem   <- chi_curve(Z, "Energy", "Treasury")

# ---- plot on screen and save as pdf -----------------------------
draw_all <- function() {
  par(mfrow = c(1, 3), mar = c(5, 6, 3, 1), mgp = c(3.2, 0.9, 0), pty = "s", las = 1,
      cex.lab = 1.8,    # axis titles: q and chi(q)
      cex.axis = 1.4,   # numbers on the axes
      cex.main = 1.8)   # panel titles: S&P500 / TLT, ...
  plot_chi_panel(list(c_sp_tlt),   "S&P500 / TLT")
  plot_chi_panel(list(c_biib_tlt), "BIIB / TLT")
  plot_chi_panel(list(c_xle_nem),  "Energy / TLT")
}
draw_all()

grDevices::pdf("case_study/figures/chi_pairs_2021.pdf", width = 12, height = 4.5, useDingbats = FALSE)
draw_all()
grDevices::dev.off()
embed_fonts("case_study/figures/chi_pairs_2021.pdf")

cat("Days:", c_sp_tlt$n[1], "\n")

