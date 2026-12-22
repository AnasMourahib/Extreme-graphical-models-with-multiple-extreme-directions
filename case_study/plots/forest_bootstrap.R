# ==============================================================================
# Estimated mixture HR forests, one PDF per tree:
#   forest_GICS.pdf (GICS tree), forest_MST_15.pdf (MST, k_tree/n = 0.15) for the main text,
#   forest_MST_015.pdf (MST, k_tree/n = 0.015) for the appendix.
#   - edge width increasing with the bootstrap mean of the edge coefficient m_st
#   - estimate of m_st on the training data written next to the blue and dashed edges
#   - solid blue  : training-data estimate m_st >= A_HIGH
#   - dashed grey : training-data estimate m_st <= A_LOW
#   - solid grey  : all other edges
#   - table per tree: m_st on the training data, bootstrap minimum, maximum and mean (CSV + LaTeX)
# Run from the root of the repository (the .Rproj folder).
# ==============================================================================
library(igraph)
source("case_study/R/embed_fonts.R")   # embed_fonts(): fonts stored in the PDF

BASE_DIR <- "case_study/results"   # one folder per tree: GICS_tree, MST_tree_kn0.015, MST_tree_kn0.15
FIG_DIR  <- "case_study/figures"
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

TREES <- c(GICS    = "GICS_tree",                # name used in the file names = result folder
           MST_15  = "MST_tree_kn0.15",          # main text
           MST_015 = "MST_tree_kn0.015")         # appendix

indices <- c("SP500", "Technology", "Energy", "Financials", "Health", "Staples",
             "Treasury", "MSFT", "XOM", "HAL", "KRE", "JNJ", "BIIB", "Gold", "NEM")
labels  <- c("S&P500", "Tech", "Energy", "Fin", "Health", "Staples",
             "TLT", "MSFT", "XOM", "HAL", "KRE", "JNJ", "BIIB", "Gold", "NEM")   # short labels for the plot

A_LOW      <- 0.1        # dashed grey if the real-data estimate of a is <= A_LOW
A_HIGH     <- 0.9        # solid blue  if the real-data estimate of a is >= A_HIGH
TOL        <- 1e-8       # a <= TOL counts as 0, a >= 1 - TOL counts as 1
WIDTH_MAX  <- 14         # line width for a bootstrap mean of 1
WIDTH_POW  <- 3          # width = 1 + WIDTH_MAX * a^WIDTH_POW (larger = more contrast between values close to 1)
edge_width <- function(a) 1 + WIDTH_MAX * a^WIDTH_POW
SHOW_A     <- TRUE       # TRUE: write the real-data estimate of a next to the blue and dashed edges; FALSE: no numbers
LABEL_POS  <- 0.7        # position of the label along the edge: 0 = parent node, 1 = child node
LABEL_OFFSET <- 0.05     # distance between an edge and its label (plot units)
LABEL_CEX  <- 1.4        # size of the coefficients next to the edges
LEVEL_GAP  <- 0.4        # vertical distance between two levels of the tree (same for all trees, so deep
# branches such as NEM-Gold-TLT get edges as long as the others)
Y_PAD      <- 0.14       # space above the root and below the deepest node
PDF_WIDTH  <- 9          # PDF width in inches (the plot spans -1.1 to 1.1 horizontally)
IN_PER_Y   <- 4.5        # PDF inches per vertical plot unit: PDF height grows with the depth of the tree
NODE_SIZE  <- 21
NODE_CEX   <- 1.8        # size of the node names
NODE_COL   <- adjustcolor("#AAC1D8")
NODE_FRAME <- "#3A6EA5"
COL_EDGE   <- "grey60"   # other edges
COL_ZERO   <- "grey60"   # dashed: real-data estimate a <= A_LOW
COL_ONE    <- "#0072B2"  # solid blue (Okabe-Ito, colour-blind safe): real-data estimate a >= A_HIGH


##### Load: tree, estimate on the real data, a of every bootstrap sample -------------
load_results <- function(folder) {
  path  <- file.path(BASE_DIR, folder)
  tree  <- readRDS(file.path(path, "tree.rds"))
  a_hat <- readRDS(file.path(path, "choice_kpair_stdf.rds"))$best_result$estimation$`estimated parameters`[, 1]
  files <- list.files(file.path(path, "bootstrap"), pattern = "^boot_.*\\.rds$", full.names = TRUE)
  a_mat <- sapply(files, function(f) readRDS(f)$parameters[, 1])     # edges x bootstrap samples
  stopifnot(nrow(a_mat) == length(E(tree)), length(a_hat) == length(E(tree)))
  e <- as_edgelist(tree, names = FALSE)
  list(tree = tree, B = length(files),
       table = data.frame(edge       = paste(labels[e[, 1]], labels[e[, 2]], sep = " -- "),
                          a_hat      = a_hat,
                          a_min      = apply(a_mat, 1, min),
                          a_max      = apply(a_mat, 1, max),
                          a_mean     = rowMeans(a_mat),
                          share_zero = rowMeans(a_mat <= TOL),           # share of bootstrap samples with a = 0
                          share_one  = rowMeans(a_mat >= 1 - TOL)))      # share of bootstrap samples with a = 1
}
results <- lapply(TREES, load_results)
for (nm in names(results)) cat(nm, ":", results[[nm]]$B, "bootstrap samples\n")


##### Layout: x spread over [-1, 1], fixed vertical distance LEVEL_GAP between levels ---
tree_layout <- function(tree) {
  lt <- layout_as_tree(tree, root = 1)                 # root = S&P 500; y = level (root on top)
  x  <- if (diff(range(lt[, 1])) > 0) -1 + 2 * (lt[, 1] - min(lt[, 1])) / diff(range(lt[, 1])) else 0 * lt[, 1]
  y  <- (lt[, 2] - max(lt[, 2])) * LEVEL_GAP           # root at 0, each level LEVEL_GAP lower
  cbind(x, y)
}
tree_ylim  <- function(lay) c(min(lay[, 2]) - Y_PAD, Y_PAD)
pdf_height <- function(tree) IN_PER_Y * diff(tree_ylim(tree_layout(tree)))   # deeper tree = taller PDF


##### Plot one forest ---------------------------------------------------------------
plot_forest <- function(res) {
  tree <- res$tree; tab <- res$table
  a_shown <- round(tab$a_hat, 2)                       # value written next to the edge
  zero <- a_shown <= A_LOW                             # real-data estimate close to 0: dashed grey
  one  <- a_shown >= A_HIGH                            # real-data estimate close to 1: solid blue
  lay  <- tree_layout(tree)
  
  par(mar = c(0.3, 0.3, 0.3, 0.3))                     # no title
  plot(tree, layout = lay, rescale = FALSE, xlim = c(-1.1, 1.1), ylim = tree_ylim(lay), asp = 0,
       vertex.size = NODE_SIZE, vertex.color = NODE_COL, vertex.frame.color = NODE_FRAME,
       vertex.label = labels, vertex.label.cex = NODE_CEX, vertex.label.color = "black", vertex.label.family = "serif",
       edge.width = edge_width(tab$a_mean),
       edge.lty   = ifelse(zero, 2, 1),
       edge.color = ifelse(zero, COL_ZERO, ifelse(one, COL_ONE, COL_EDGE)))
  
  if (!SHOW_A) return(invisible(NULL))
  
  # real-data estimate of a next to each edge: at LABEL_POS along the edge (from the parent),
  # shifted perpendicular to the edge
  e  <- ends(tree, E(tree), names = FALSE)
  up <- lay[e[, 1], 2] >= lay[e[, 2], 2]                # parent = higher node
  par_id <- ifelse(up, e[, 1], e[, 2]); chi_id <- ifelse(up, e[, 2], e[, 1])
  x0 <- lay[par_id, 1]; y0 <- lay[par_id, 2]; x1 <- lay[chi_id, 1]; y1 <- lay[chi_id, 2]
  dx <- x1 - x0; dy <- y1 - y0; len <- sqrt(dx^2 + dy^2)
  px <- -dy / len; py <- dx / len                       # unit vector perpendicular to the edge
  s  <- ifelse(px < 0 | (px == 0 & py < 0), -1, 1)    # always put the label on the right-hand side
  px <- s * px; py <- s * py
  off <- LABEL_OFFSET + 0.003 * edge_width(tab$a_mean)  # further away for wider edges
  show <- zero | one                                    # labels only on blue and dashed edges
  text((x0 + LABEL_POS * dx + off * px)[show], (y0 + LABEL_POS * dy + off * py)[show],
       formatC(tab$a_hat[show], format = "f", digits = 2), cex = LABEL_CEX, col = "black", family = "serif")
}

for (nm in names(results)) {
  plot_forest(results[[nm]])                                                    # on screen
  pdf(file.path(FIG_DIR, paste0("forest_", nm, ".pdf")), width = PDF_WIDTH, height = pdf_height(results[[nm]]$tree))
  plot_forest(results[[nm]])
  dev.off()
  embed_fonts(file.path(FIG_DIR, paste0("forest_", nm, ".pdf")))
  cat("Saved", file.path(FIG_DIR, paste0("forest_", nm, ".pdf")), "\n")
}


##### Legend (separate PDF, optional) -----------------------------------------------
draw_legend <- function() {
  par(mar = c(0, 0, 0, 0))
  plot.new(); plot.window(xlim = c(0, 1), ylim = c(0, 1))
  vals <- c(0.25, 0.5, 0.75, 1)
  legend("center", horiz = TRUE, bty = "n", cex = 0.85,
         legend = c(sprintf("mean m = %.2f", vals),
                    sprintf("estimated m \u2265 %.1f", A_HIGH), sprintf("estimated m \u2264 %.1f", A_LOW)),
         lwd = c(edge_width(vals), 4, 3), lty = c(rep(1, length(vals)), 1, 2),
         col = c(rep(COL_EDGE, length(vals)), COL_ONE, COL_ZERO), seg.len = 3)
}
pdf(file.path(FIG_DIR, "forest_legend.pdf"), width = 11, height = 0.7); draw_legend(); dev.off()
embed_fonts(file.path(FIG_DIR, "forest_legend.pdf"))


##### Tables: m_st on the training data, bootstrap minimum, maximum and mean ---------
for (nm in names(results)) {
  tab <- results[[nm]]$table
  out <- data.frame(Edge = tab$edge, Estimate = tab$a_hat, Min = tab$a_min, Max = tab$a_max, Mean = tab$a_mean)
  out <- out[order(-out$Estimate), ]
  cat("\n==", nm, "==\n"); print(format(out, digits = 2, nsmall = 2), row.names = FALSE)
  write.csv(out, file.path(FIG_DIR, paste0("a_per_edge_", nm, ".csv")), row.names = FALSE)
  
  # LaTeX table
  rows <- sprintf("%s & %.2f & %.2f & %.2f & %.2f \\\\", out$Edge, out$Estimate, out$Min, out$Max, out$Mean)
  tex  <- c("\\begin{tabular}{lcccc}", "\\hline",
            "Edge & Estimate & Min & Max & Mean \\\\", "\\hline", rows, "\\hline", "\\end{tabular}")
  writeLines(tex, file.path(FIG_DIR, paste0("a_per_edge_", nm, ".tex")))
}

# LaTeX, main text (GICS tree and MST with k_tree/n = 0.15 side by side):
# \begin{figure}[!htbp]
#   \centering
#   \begin{subfigure}{0.49\textwidth}\centering\includegraphics[width=\linewidth]{Figures_casestudy/forest_GICS.pdf}\caption{}\label{fig:forest_gics}\end{subfigure}\hfill
#   \begin{subfigure}{0.49\textwidth}\centering\includegraphics[width=\linewidth]{Figures_casestudy/forest_MST_15.pdf}\caption{}\label{fig:forest_MST_15}\end{subfigure}
#   \caption{...}
#   \label{fig:forests}
# \end{figure}
# Appendix: forest_MST_015.pdf in its own figure.
