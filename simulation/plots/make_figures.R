# ==============================================================================
# Figures of the simulation study (Appendix "Simulation study" of the paper)
#
# Run from the root of the repository (takes a few seconds):
#   Rscript simulation/plots/make_figures.R
#
# Input : simulation/results/...   (one result_<seed>.rds per repetition)
# Output: simulation/figures/
#   scoreSHD_tail_fraction.pdf  structural Hamming distance vs k_pair/n
#   scoreEDS_tail_fraction.pdf  extreme directions recovery distance vs k_pair/n
#   score_sample_size.pdf       ITRE / SHD / EDRD vs sample size n
#   scores_dimension.pdf        ITRE / SHD / EDRD vs dimension d
#   computation_time_dimension.csv  average running time per dimension (table)
#
# The paper reads these files from Figures_simulation/ (same file names).
# ==============================================================================

results_dir <- file.path("simulation", "results")
figures_dir <- file.path("simulation", "figures")

if (!dir.exists(results_dir)) {
  stop("Results not found: run this script from the root of the repository.")
}
dir.create(figures_dir, recursive = TRUE, showWarnings = FALSE)


# ------------------------------------------------------------------------------
# Embed the fonts in a PDF figure made with pdf(). By default, R does not store Helvetica, Times and Symbol
# in the file. The figure itself does not change. Needs Ghostscript; without it, the figure is kept as it is,
# with a warning. Check: pdffonts file.pdf (every font must have "yes" under "emb").
# ------------------------------------------------------------------------------

embed_fonts <- function(file) {
  tryCatch(grDevices::embedFonts(file, options = "-dPDFSETTINGS=/prepress"),   # without this option, the standard fonts are not embedded
           error = function(e) warning("Fonts not embedded in ", file, ": ", conditionMessage(e), call. = FALSE))
  invisible(file)
}


# ------------------------------------------------------------------------------
# Helper: average the scores over all repetitions stored in a folder
# ------------------------------------------------------------------------------

average_scores <- function(folder, fields) {
  files <- list.files(folder, pattern = "^result_[0-9]+\\.rds$", full.names = TRUE)
  if (length(files) == 0) stop("No result files in ", folder)

  sums <- NULL
  for (f in files) {
    res <- readRDS(f)
    if (any(is.nan(res$SHD))) message("NaN in SHD: ", f)
    values <- lapply(fields, function(field) res[[field]])
    names(values) <- fields
    if (is.null(sums)) {
      sums <- values
    } else {
      for (field in fields) sums[[field]] <- sums[[field]] + values[[field]]
    }
  }
  message(folder, ": ", length(files), " repetitions")
  lapply(sums, function(s) s / length(files))
}


# ------------------------------------------------------------------------------
# Common plotting style
# ------------------------------------------------------------------------------

colors_n <- c("N500" = "#E69F00", "N1000" = "#56B4E9", "N5000" = "#009E73")
colors_score <- c("SHD" = "#E69F00", "EDS" = "#56B4E9", "MST" = "#009E73")

add_curve <- function(x, y, col) {
  lines(x, y, col = col, lwd = 2.5)
  points(x, y, col = col, pch = 16, cex = 1.2)
}

empty_plot <- function(xlim, ylim, xlab, ylab, x_ticks) {
  plot(
    NA,
    xlim = xlim, ylim = ylim,
    xlab = xlab, ylab = ylab,
    cex.lab = 1.3, cex.axis = 1.3,
    xaxt = "n"
  )
  axis(1, at = x_ticks, labels = x_ticks, cex.axis = 1.3)
  grid(nx = NULL, ny = NULL, lty = 2, col = "lightgray")
}


# ==============================================================================
# 1. Effect of the tail fraction k_pair/n (d = 10; n = 500, 1000, 5000)
#    Small tail fractions (more extreme) on the right; y-axis up to the largest
#    value of the curves.
# ==============================================================================

kn_values <- seq(0.01, 0.2, by = 0.01)

tail_dirs <- c(
  "N500"  = file.path(results_dir, "tail_fraction", "N500"),
  "N1000" = file.path(results_dir, "tail_fraction", "N1000"),
  "N5000" = file.path(results_dir, "tail_fraction", "N5000")
)

tail_scores <- lapply(tail_dirs, average_scores, fields = c("SHD", "EDS"))

# For n = 500 the smallest tail fraction (0.01) is not computed, so each curve is
# matched to the largest tail fractions it has.
x_for <- function(y) tail(kn_values, length(y))

plot_tail_fraction <- function(field, ylab, file_name) {
  y_max <- max(sapply(tail_scores, function(s) max(s[[field]])))

  pdf(file.path(figures_dir, file_name), width = 6, height = 6)
  par(mgp = c(2, 0.7, 0))
  empty_plot(
    xlim = rev(range(kn_values)),          # reversed axis
    ylim = c(0, y_max),
    xlab = expression("Tail fraction " * k[pair] / n),
    ylab = ylab,
    x_ticks = seq(0, 0.2, by = 0.05)
  )
  for (n_label in names(tail_scores)) {
    y <- tail_scores[[n_label]][[field]]
    add_curve(x_for(y), y, colors_n[n_label])
  }
  dev.off()
  embed_fonts(file.path(figures_dir, file_name))
}

plot_tail_fraction("SHD", "Structural Hamming distance", "scoreSHD_tail_fraction.pdf")
plot_tail_fraction("EDS", "Extreme directions recovery distance", "scoreEDS_tail_fraction.pdf")


# ==============================================================================
# 2. Effect of the sample size n (d = 10, k_pair = floor(0.05 n))
#    y-axis up to the largest value of the curves.
# ==============================================================================

n_values <- c(200, 300, 400, 500, seq(1000, 5000, by = 500))

size_scores <- average_scores(
  file.path(results_dir, "sample_size"),
  fields = c("SHD", "EDS", "MST_recovery")
)

pdf(file.path(figures_dir, "score_sample_size.pdf"), width = 6, height = 6)
par(mgp = c(2, 0.7, 0))
empty_plot(
  xlim = range(n_values),
  ylim = c(0, max(size_scores$SHD, size_scores$EDS, size_scores$MST_recovery)),
  xlab = "Sample size n",
  ylab = "Score (ITRE / SHD / EDRD)",
  x_ticks = seq(1000, 5000, by = 1000)
)
add_curve(n_values, size_scores$SHD, colors_score["SHD"])
add_curve(n_values, size_scores$EDS, colors_score["EDS"])
add_curve(n_values, size_scores$MST_recovery, colors_score["MST"])
dev.off()
embed_fonts(file.path(figures_dir, "score_sample_size.pdf"))


# ==============================================================================
# 3. Effect of the dimension d (n = 5000, k_pair = 250) and computation time
#    y-axis up to the largest value of the curves.
# ==============================================================================

d_values <- c(5, 10, 15, 50, 100, 150, 200)

dim_scores <- average_scores(
  file.path(results_dir, "dimension"),
  fields = c("SHD", "EDS", "MST_recovery", "time")
)

pdf(file.path(figures_dir, "scores_dimension.pdf"), width = 6, height = 6)
par(mgp = c(2, 0.7, 0))
empty_plot(
  xlim = range(d_values),
  ylim = c(0, max(dim_scores$SHD, dim_scores$EDS, dim_scores$MST_recovery)),
  xlab = "Dimension d",
  ylab = "Score (ITRE / SHD / EDRD)",
  x_ticks = seq(50, 200, by = 50)
)
add_curve(d_values, dim_scores$SHD, colors_score["SHD"])
add_curve(d_values, dim_scores$EDS, colors_score["EDS"])
add_curve(d_values, dim_scores$MST_recovery, colors_score["MST"])
dev.off()
embed_fonts(file.path(figures_dir, "scores_dimension.pdf"))

# Average computation time (seconds), as in the table next to the figure
time_table <- data.frame(d = d_values, time_seconds = dim_scores$time)
write.csv(time_table, file.path(figures_dir, "computation_time_dimension.csv"), row.names = FALSE)
print(time_table)
