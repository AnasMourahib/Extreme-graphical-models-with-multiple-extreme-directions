# ============================================================
# garch_filter(): GARCH filtering of a set of price series
#
#   For each node:
#     1. daily losses in percent: -100 * diff(log(price))  (loss > 0 = price down)
#     2. fit 12 GARCH(1,1) candidates and keep the smallest BIC:
#          mean:       constant or AR(1)
#          variance:   sGARCH (standard) or gjrGARCH (asymmetric)
#          innovation: normal, Student-t, skewed Student-t
#     3. standardized residuals Z = (X - mu_t) / sigma_t
#   Diagnostics: Ljung-Box on Z, Z^2 and raw losses^2; extremal index
#   (Ferro & Segers 2003) of raw losses and residuals at the 95% quantile.
#
#   Usage:
#     source("R_functions/garch_filter.R")
#     g <- garch_filter(prices, end_date = "2021-12-31")
#     g$Z            # GARCH residuals (xts), input for the extremes model
#     g$diag_table   # diagnostics
# ============================================================

library(xts)
library(rugarch)
library(extRemes)

garch_filter <- function(prices,
                         start_date = NULL,     # e.g. "2006-07-01"; NULL = from the first day
                         end_date   = NULL,     # e.g. "2021-12-31"; NULL = until the last day
                         drop       = NULL,     # node names to remove, e.g. c("OXY")
                         lb_lag     = 10,       # Ljung-Box lag
                         ext_prob   = 0.95,     # threshold for the extremal index
                         verbose    = TRUE,
                         plot       = TRUE) {

  # ---- 1. Period, nodes and losses ----------------------------
  period <- paste0(if (is.null(start_date)) "" else start_date, "/",
                   if (is.null(end_date))   "" else end_date)
  prices <- prices[period, setdiff(colnames(prices), drop)]
  losses <- na.omit(-100 * diff(log(prices)))
  nodes  <- colnames(losses)
  if (verbose) cat("Losses:", nrow(losses), "days x", length(nodes), "nodes,",
                   format(start(losses)), "to", format(end(losses)), "\n")

  # ---- 2. Candidate specifications ----------------------------
  candidates <- expand.grid(ar       = c(0, 1),
                            variance = c("sGARCH", "gjrGARCH"),
                            dist     = c("norm", "std", "sstd"),
                            stringsAsFactors = FALSE)
  candidates$label <- paste(ifelse(candidates$ar == 1, "AR1", "const"),
                            candidates$variance, candidates$dist, sep = "-")

  make_spec <- function(ar, variance, dist) {
    ugarchspec(mean.model         = list(armaOrder = c(ar, 0), include.mean = TRUE),
               variance.model     = list(model = variance, garchOrder = c(1, 1)),
               distribution.model = dist)
  }
  safe_fit <- function(spec, x) {   # NULL if the fit crashes or does not converge
    f <- tryCatch(ugarchfit(spec, data = x, solver = "hybrid"), error = function(e) NULL)
    if (is.null(f) || convergence(f) != 0) return(NULL)
    f
  }

  # ---- 3. Fit all candidates, select by BIC -------------------
  bic_table <- matrix(NA, nrow = length(nodes), ncol = nrow(candidates),
                      dimnames = list(nodes, candidates$label))
  fits <- list()
  for (nm in nodes) {
    if (verbose) cat("Fitting", nm, "... ")
    node_fits <- list()
    for (k in seq_len(nrow(candidates))) {
      lab <- candidates$label[k]
      f <- safe_fit(make_spec(candidates$ar[k], candidates$variance[k], candidates$dist[k]),
                    losses[, nm])
      if (!is.null(f)) {
        node_fits[[lab]]   <- f
        bic_table[nm, lab] <- infocriteria(f)["Bayes", 1]
      }
    }
    if (all(is.na(bic_table[nm, ]))) stop("No specification converged for ", nm)
    best <- names(which.min(bic_table[nm, ]))
    fits[[nm]] <- node_fits[[best]]
    if (verbose) cat("selected", best, "\n")
  }
  selected <- sapply(nodes, function(nm) names(which.min(bic_table[nm, ])))

  # ---- 4. Residuals, volatilities, conditional means ----------
  Z     <- do.call(merge, lapply(fits, residuals, standardize = TRUE))
  Sigma <- do.call(merge, lapply(fits, sigma))
  Mu    <- do.call(merge, lapply(fits, fitted))
  colnames(Z) <- colnames(Sigma) <- colnames(Mu) <- nodes

  # ---- 5. Diagnostics -----------------------------------------
  ext_index <- function(x) {
    x <- as.numeric(x)
    as.numeric(extremalindex(x, threshold = quantile(x, ext_prob), method = "intervals")[1])
  }
  diag_table <- do.call(rbind, lapply(nodes, function(nm) {
    f  <- fits[[nm]]; cf <- coef(f)
    z  <- as.numeric(Z[, nm]); x <- as.numeric(losses[, nm])
    getc <- function(p) if (p %in% names(cf)) unname(cf[p]) else NA
    data.frame(node = nm, model = selected[nm],
               ar1 = getc("ar1"), alpha = getc("alpha1"), beta = getc("beta1"),
               gamma = getc("gamma1"), persistence = persistence(f), t_df = getc("shape"),
               LB_Z_p    = Box.test(z,   lag = lb_lag, type = "Ljung-Box")$p.value,
               LB_Z2_p   = Box.test(z^2, lag = lb_lag, type = "Ljung-Box")$p.value,
               LB_raw2_p = Box.test(x^2, lag = lb_lag, type = "Ljung-Box")$p.value,
               theta_raw = ext_index(x), theta_Z = ext_index(z),
               row.names = NULL)
  }))
  num_cols <- sapply(diag_table, is.numeric)
  diag_table[num_cols] <- round(diag_table[num_cols], 3)
  if (verbose) { print(diag_table); cat("\nSelected:\n"); print(table(selected)) }

  # ---- 6. Plot: extremal index raw vs residuals ---------------
  if (plot) {
    op <- par(mar = c(6, 4, 3, 1))
    barplot(t(as.matrix(diag_table[, c("theta_raw", "theta_Z")])),
            beside = TRUE, names.arg = diag_table$node, las = 2,
            legend.text = c("raw losses", "GARCH residuals"),
            args.legend = list(x = "topleft", bty = "n"),
            ylim = c(0, 1.15), ylab = paste0("extremal index (", ext_prob * 100, "% threshold)"),
            main = paste(format(start(losses)), "to", format(end(losses))))
    abline(h = 1, lty = 2)
    par(op)
  }

  list(Z = Z, Sigma = Sigma, Mu = Mu, losses = losses, fits = fits,
       diag_table = diag_table, bic_table = bic_table, selected = selected,
       period = c(start = format(start(losses)), end = format(end(losses))))
}



# GARCH filtering of the test period with the coefficients estimated on the training period (no refit).
#   fits   : list of fitted GARCH models per component (garch_2021$fits)
#   prices : xts of daily prices (all days, training and test)
#   from   : first day of the test period
# Returns the standardised residuals Z and the losses (in %) from 'from' onwards.
filter_with_fixed <- function(fits, prices, from = "2022-01-01") {
  losses <- na.omit(-100 * diff(log(prices)))
  Zt <- do.call(merge, lapply(names(fits), function(nm) {
    sp <- getspec(fits[[nm]]); setfixed(sp) <- as.list(coef(fits[[nm]]))
    residuals(ugarchfilter(sp, losses[, nm]), standardize = TRUE)
  }))
  colnames(Zt) <- names(fits)
  list(Z = Zt[paste0(from, "/")], losses = losses[paste0(from, "/")])
}

###Apply it to get the test dataset using the fitted coefficient on the train set 


#prices     <- readRDS("Data/financial_market_data.rds")   # daily prices, 2006 to 2026
#garch_2021 <- readRDS("Data/garch_2021.rds")              # GARCH fits of the training period

#indices <- c("SP500", "Technology", "Energy", "Financials", "Health", "Staples",
#             "Treasury", "MSFT", "XOM", "HAL", "KRE", "JNJ", "BIIB", "Gold", "NEM")

#test   <- filter_with_fixed(garch_2021$fits, prices, from = "2022-01-01")
#Z_test <- list(Z      = test$Z["/2026-09-30", indices],        # test residuals
 #              losses = test$losses["/2026-09-30", indices])   # test losses (%)

#Z_test$Z        # residuals
#Z_test$losses   # losses
#saveRDS(Z_test , file = "Data/Agnostic_Garch_2022_26.rds")
