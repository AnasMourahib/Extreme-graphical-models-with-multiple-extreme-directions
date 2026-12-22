# ==============================================================================
# Empirical MSTs (Engelke & Volgushev 2022) at several k_tree/n, compared with the GICS tree
#   - same style as the forest figures (flattened tree layout rooted at S&P 500, serif labels)
#   - constant edge width
#   - edges that are not in the GICS tree in orange (Okabe-Ito vermillion, colour-blind safe)
#   - one PDF per tree, no title (place them with subfigure in LaTeX)
# Needs only: garch_2021 (GARCH residuals) and the GICS tree edge list
# ==============================================================================
library(graphicalExtremes)
library(igraph)
library(xts)
source("case_study/R/embed_fonts.R")   # embed_fonts(): fonts stored in the PDF

garch_2021 <- readRDS("case_study/data/garch_2021.rds")
tree_edges <- read.csv("case_study/data/economic_tree.csv")
FIG_DIR    <- "case_study/figures"
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

indices <- c("SP500", "Technology", "Energy", "Financials", "Health", "Staples",
             "Treasury", "MSFT", "XOM", "HAL", "KRE", "JNJ", "BIIB", "Gold", "NEM")
labels  <- c("S&P500", "Tech", "Energy", "Fin", "Health", "Staples",
             "TLT", "MSFT", "XOM", "HAL", "KRE", "JNJ", "BIIB", "Gold", "NEM")   # as in the forest figures

data <- as.matrix(zoo::coredata(garch_2021$Z[, indices]))
d <- ncol(data)

##### GICS tree ------------------------------------------------------------------
edge_index <- cbind(match(tree_edges$parent, indices),
                    match(tree_edges$child,  indices))
stopifnot(!anyNA(edge_index), nrow(edge_index) == d - 1)
GICS_tree <- make_graph(as.vector(t(edge_index)), n = d, directed = FALSE)
stopifnot(is_tree(GICS_tree))

##### Empirical MSTs ---------------------------------------------------------------
kn_show <- c(0.015, 0.04, 0.15)
msts    <- lapply(kn_show, function(kn) emst(data, p = 1 - kn, method = "vario")$graph)

edge_names_of <- function(g) {                      # edges as sorted "A-B" strings, to compare trees
  e <- t(apply(as_edgelist(g, names = FALSE), 1, sort))
  paste(indices[e[, 1]], indices[e[, 2]], sep = "-")
}
gics_edges <- edge_names_of(GICS_tree)

graphs <- c(list(GICS = GICS_tree),
            setNames(msts, paste0("MST_", sub("0\\.", "", format(kn_show)))))   # MST_015, MST_040, MST_150

##### Plot settings (as in plot_forests.R) -------------------------------------------
Y_RANGE    <- 0.6
PDF_WIDTH  <- 9
PDF_HEIGHT <- 6.5
NODE_SIZE  <- 18
NODE_CEX   <- 1.4
NODE_COL   <- adjustcolor("#AAC1D8")
NODE_FRAME <- "#3A6EA5"
EDGE_WIDTH <- 4
COL_EDGE   <- "grey60"    # edge also in the GICS tree
COL_NEW    <- "#D55E00"   # edge not in the GICS tree

plot_tree <- function(g) {
  lay <- norm_coords(layout_as_tree(g, root = 1), xmin = -1, xmax = 1, ymin = -Y_RANGE, ymax = Y_RANGE)   # root = S&P 500
  par(mar = c(0.3, 0.3, 0.3, 0.3))
  plot(g, layout = lay, rescale = FALSE, xlim = c(-1.1, 1.1), ylim = c(-Y_RANGE - 0.12, Y_RANGE + 0.12), asp = 0,
       vertex.size = NODE_SIZE, vertex.color = NODE_COL, vertex.frame.color = NODE_FRAME,
       vertex.label = labels, vertex.label.cex = NODE_CEX, vertex.label.color = "black", vertex.label.family = "serif",
       edge.width = EDGE_WIDTH,
       edge.color = ifelse(edge_names_of(g) %in% gics_edges, COL_EDGE, COL_NEW))
}

for (nm in names(graphs)) {
  plot_tree(graphs[[nm]])                                                        # on screen
  pdf(file.path(FIG_DIR, paste0("tree_", nm, ".pdf")), width = PDF_WIDTH, height = PDF_HEIGHT)
  plot_tree(graphs[[nm]])
  dev.off()
  embed_fonts(file.path(FIG_DIR, paste0("tree_", nm, ".pdf")))
}

##### Edges that differ from the GICS tree, for each k/n -----------------------------
for (i in seq_along(msts)) {
  ed <- edge_names_of(msts[[i]])
  cat(sprintf("\nk/n = %.3f\n  not in GICS : %s\n  GICS missing: %s\n", kn_show[i],
              paste(setdiff(ed, gics_edges), collapse = ", "),
              paste(setdiff(gics_edges, ed), collapse = ", ")))
}
