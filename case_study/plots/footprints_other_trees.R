# Figure fig:failure_patterns (Section 6.3) for the two other trees, GICS_tree and MST_tree_kn0.015 (supplement).
# Same code as failure_patterns_99_95_unstructured.R (tree MST_tree_kn0.15), written as a function of the tree folder
# and the output name: mixture Husler-Reiss forest and Husler-Reiss tree of the given tree, and the mixture
# Husler-Reiss model without graph (PLS fit, folder mix_HR_unstructure; the same for every tree).
#  (a) per pattern J: observed share among the 132 test days with an exceedance (black bar), and the conditional
#      probability under each model (bootstrap median = point, 5%/95% quantiles = segment), log scale; below, the
#      membership matrix and the observed test counts. Patterns shown: observed at least once in the test period, or
#      median probability >= 0.005 under at least one of the three models.
#  (b) conditional log score over the 132 test days, over the 100 bootstrap fits of each model.
# Input: case_study/results/<tree>/failure_patterns_99_95_{observed,patterns,scores}.csv and
#        case_study/results/mix_HR_unstructure/failure_patterns_99_95_{patterns,scores}.csv.
# Output: case_study/figures/failure_patterns_99_95_{conditional,logscore}_unstructured_<name>_R.pdf.
# Run from the root of the code repository.

source("case_study/R/embed_fonts.R")   # embed_fonts(): fonts stored in the PDF
unstructured_figures <- function(tree, name) {
  P_tree  <- file.path("case_study/results", tree, "failure_patterns_99_95")
  P_unstr <- "case_study/results/mix_HR_unstructure/failure_patterns_99_95"
  include_ambiguous <- TRUE      # FALSE: clear patterns only
  LO <- 1e-4                     # values <= LO (including 0) are drawn at LO

  # Observed counts in the test period; N = number of test days with at least one 0.99-exceedance (132)
  obs <- read.csv(paste0(P_tree, "_observed.csv"), stringsAsFactors = FALSE)
  obs <- obs[obs$pattern != "n_days", ]
  N <- sum(obs$test[obs$pattern != "none"])
  obs_test <- setNames(obs$test, obs$pattern)

  # Model probabilities per bootstrap sample b; a pattern missing for some b has probability 0 there
  pat <- rbind(read.csv(paste0(P_tree, "_patterns.csv"), stringsAsFactors = FALSE),
               read.csv(paste0(P_unstr, "_patterns.csv"), stringsAsFactors = FALSE))
  pat <- pat[pat$pattern != "none", c("b", "model", "pattern", "cond")]
  Bs <- lapply(split(pat$b, pat$model), function(b) sort(unique(b)))
  by_mp <- split(pat[, c("b", "cond")], paste(pat$model, pat$pattern, sep = "|"))
  qfun <- function(J, m) {
    x <- numeric(length(Bs[[m]]))
    s <- by_mp[[paste(m, J, sep = "|")]]
    if (!is.null(s)) x[match(s$b, Bs[[m]])] <- s$cond
    quantile(x, c(0.5, 0.05, 0.95), names = FALSE)
  }

  # Patterns to show
  models <- c("mix", "unstructured", "HR")
  pats <- setdiff(union(unique(pat$pattern), names(obs_test)), "none")
  if (!include_ambiguous) pats <- setdiff(pats, "ambiguous")
  rows <- do.call(rbind, lapply(pats, function(J) {
    k <- if (J %in% names(obs_test)) obs_test[[J]] else 0
    q <- unlist(lapply(models, function(m) qfun(J, m)))
    data.frame(pattern = J, k = k, o = k / N, t(setNames(q, paste0(rep(models, each = 3), c("50", "05", "95")))), stringsAsFactors = FALSE)
  }))
  rows <- rows[rows$k > 0 | rows$mix50 >= 0.005 | rows$HR50 >= 0.005 | rows$unstructured50 >= 0.005, ]
  rows <- rows[order(rows$pattern == "ambiguous", rows$o, rows$mix50), ]

  comp <- strsplit("SP500+Technology+Energy+Financials+Health+Staples+Treasury+MSFT+XOM+HAL+KRE+JNJ+BIIB+Gold+NEM", "+", fixed = TRUE)[[1]]
  f <- function(x) pmax(x, LO)
  n <- nrow(rows); x <- seq_len(n)
  cols <- c(mix = "#1f77b4", unstructured = "#2ca02c", HR = "#d62728")
  pchs <- c(mix = 16, unstructured = 17, HR = 15)
  offs <- c(mix = -0.25, unstructured = 0, HR = 0.25)
  labs <- c(mix = "mixture H\u00fcsler-Reiss forest", unstructured = "mixture H\u00fcsler-Reiss, no graph", HR = "H\u00fcsler-Reiss tree")

  # (a) probabilities of the patterns
  cairo_pdf(paste0("case_study/figures/failure_patterns_99_95_conditional_unstructured_", name, "_R.pdf"), width = 7.2, height = 5.4)  # cairo_pdf: embeds the font, so the umlaut in Hüsler is rendered
  layout(matrix(1:2, 2), heights = c(1, 0.95))
  par(mar = c(0.3, 5.5, 2.4, 0.5), mgp = c(2.5, 0.6, 0), cex.lab = 0.85)
  plot(NA, xlim = c(0.5, n + 0.5), ylim = c(LO * 0.7, 1.2), log = "y", xaxt = "n", yaxt = "n", xaxs = "i", xlab = "", ylab = expression(hat(p)[J] * ",  " * hat(pi)[J]))
  abline(h = 10^(-4:0), col = adjustcolor("grey", 0.5), lwd = 0.6)
  abline(h = LO * 1.25, col = "grey", lty = 3)
  for (m in models) {
    segments(x + offs[m], f(rows[[paste0(m, "05")]]), x + offs[m], f(rows[[paste0(m, "95")]]), col = cols[m], lwd = 1.5)
    points(x + offs[m], f(rows[[paste0(m, "50")]]), pch = pchs[m], col = cols[m], cex = 0.8)
  }
  segments(x - 0.4, f(rows$o), x + 0.4, f(rows$o), col = "black", lwd = 1.6)
  axis(2, at = 10^(-4:0), labels = expression("" <= 10^-4, 10^-3, 10^-2, 10^-1, 1), las = 1, cex.axis = 0.8)
  legend(x = mean(par("usr")[1:2]), y = 10^par("usr")[4], xjust = 0.5, yjust = 0, ncol = 2,
         legend = c(as.expression(lapply(labs, function(l) bquote(hat(p)[J] ~ .(l)))), expression(hat(pi)[J] ~ "observed (test period)")),
         pch = c(pchs, NA), lty = c(NA, NA, NA, 1), lwd = c(NA, NA, NA, 1.6), col = c(cols, "black"), bty = "n", cex = 0.78, xpd = NA)
  par(mar = c(1.6, 5.5, 0.2, 0.5))
  m <- length(comp)
  plot(NA, xlim = c(0.5, n + 0.5), ylim = c(0.5, m + 0.5), xaxs = "i", yaxs = "i", axes = FALSE, xlab = "", ylab = "")
  rect(0.5, seq(1, m, 2) - 0.5, n + 0.5, seq(1, m, 2) + 0.5, col = "grey95", border = NA)
  for (i in seq_len(n)) {
    if (rows$pattern[i] == "ambiguous") { text(i, (m + 1) / 2, "ambiguous", srt = 90, cex = 0.65); next }
    inJ <- comp %in% strsplit(rows$pattern[i], "+", fixed = TRUE)[[1]]
    yy <- m + 1 - seq_len(m)
    points(rep(i, m), yy, pch = 16, cex = ifelse(inJ, 1.15, 0.75), col = ifelse(inJ, "black", "grey80"))
  }
  axis(2, at = m + 1 - seq_len(m), labels = comp, las = 1, cex.axis = 0.65, tick = FALSE, line = -0.6)
  axis(1, at = x, labels = rows$k, tick = FALSE, cex.axis = 0.65, line = -1)
  mtext("count", side = 1, at = 0.3, line = -1 + par("mgp")[2], cex = 0.65 * par("cex"), adj = 1)  # same line as the counts
  dev.off()

  # (b) conditional log scores (the bootstrap samples of the model without graph are other resamples, so the three
  # boxplots are not paired)
  S <- rbind(read.csv(paste0(P_tree, "_scores.csv"), stringsAsFactors = FALSE),
             read.csv(paste0(P_unstr, "_scores.csv"), stringsAsFactors = FALSE))
  scores <- lapply(rev(models), function(m) S$logscore_cond[S$model == m])
  pdf(paste0("case_study/figures/failure_patterns_99_95_logscore_unstructured_", name, "_R.pdf"), width = 7.2, height = 2.3)
  par(mar = c(3.2, 13, 0.5, 0.5), mgp = c(2, 0.6, 0), cex.lab = 0.85)
  boxplot(scores, horizontal = TRUE, names = labs[rev(models)], col = adjustcolor(cols[rev(models)], 0.55), outline = FALSE, las = 1, boxwex = 0.55, cex.axis = 0.8, xlab = "conditional log score")
  dev.off()
  embed_fonts(paste0("case_study/figures/failure_patterns_99_95_logscore_unstructured_", name, "_R.pdf"))
}

for (tr in list(c("GICS_tree", "GICS"), c("MST_tree_kn0.015", "MST_015"))) {
  unstructured_figures(tr[1], tr[2])
}
