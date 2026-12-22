# ==============================================================================
# Score SSE_l(k_pair / n_train) as a function of k_pair / n_train, for each tree
#   (GICS, MST at k_tree/n = 0.015, MST at k_tree/n = 0.15).
# Same style as the k_tree error plot: black open circles; y-axis label on the left panel only; no titles.
# Uses choice_kpair_stdf.rds in each result folder ($summary: tail_probability, loss).
# ==============================================================================

source("case_study/R/embed_fonts.R")   # embed_fonts(): fonts stored in the PDF
BASE_DIR <- "case_study/results"
FIG_DIR  <- "case_study/figures"
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

TREES <- c(GICS    = "GICS_tree",
           MST_015 = "MST_tree_kn0.015",
           MST_15  = "MST_tree_kn0.15")

##### Load -------------------------------------------------------------------------
scores <- lapply(TREES, function(folder) {
  s <- readRDS(file.path(BASE_DIR, folder, "choice_kpair_stdf.rds"))$summary
  s <- s[order(s$tail_probability), ]
  data.frame(kn = s$tail_probability, score = s$loss)
})
for (nm in names(scores)) {
  s <- scores[[nm]]; b <- which.min(s$score)
  cat(nm, ": selected k_pair/n_train =", s$kn[b], "| score =", signif(s$score[b], 3), "\n")
}

##### Plot -------------------------------------------------------------------------
plot_score <- function(s, show_ylab) {
  plot(s$kn, s$score, pch = 1, col = "black", las = 1,
       xlab = expression(k[pair]/n[train]),
       ylab = if (show_ylab) expression(widehat(plain(SSE))[l](k[pair]/n[train])) else "")
}

draw_all <- function() {
  par(mfrow = c(1, 3), mar = c(5, 6.5, 1, 1), mgp = c(3.5, 0.9, 0), pty = "s", las = 1,
      cex.lab = 1.8, cex.axis = 1.4)
  for (k in seq_along(scores)) plot_score(scores[[k]], show_ylab = (k == 1))
}
draw_all()

pdf(file.path(FIG_DIR, "kpair_scores.pdf"), width = 13, height = 4.5, useDingbats = FALSE)
draw_all()
dev.off()
embed_fonts(file.path(FIG_DIR, "kpair_scores.pdf"))
