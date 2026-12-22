# ==============================================================================
# Choice of k_tree (Engelke & Volgushev 2022): distance between the empirical chi
# and the chi implied by completing Gamma on a tree, for the MST and the GICS tree.
# Needs only the GARCH residuals (garch_2021) and the GICS tree edge list.
# ==============================================================================
library(graphicalExtremes)
library(igraph)
library(xts)
source("case_study/R/embed_fonts.R")   # embed_fonts(): fonts stored in the PDF

garch_2021 <- readRDS("case_study/data/garch_2021.rds")
tree_edges <- read.csv("case_study/data/economic_tree.csv")

indices <- c("SP500", "Technology", "Energy", "Financials", "Health", "Staples",
             "Treasury", "MSFT", "XOM", "HAL", "KRE", "JNJ", "BIIB", "Gold", "NEM")
data <- as.matrix(zoo::coredata(garch_2021$Z[, indices]))
d <- ncol(data)

##### GICS tree ------------------------------------------------------------------
edge_index <- cbind(match(tree_edges$parent, indices),
                    match(tree_edges$child,  indices))
stopifnot(!anyNA(edge_index), nrow(edge_index) == d - 1)
GICS_tree <- make_graph(as.vector(t(edge_index)), n = d, directed = FALSE)
stopifnot(is_tree(GICS_tree))

##### Error between empirical chi and tree-completed chi ---------------------------
G_tree_err <- function(G, tree) {
  chi       <- Gamma2chi(G)
  chi_compl <- Gamma2chi(complete_Gamma(Gamma = G, graph = tree))
  mean(abs(chi[upper.tri(chi)] - chi_compl[upper.tri(chi)])^2)
}

p_vec     <- seq(0.8, 0.99, length.out = 150)
G_list    <- lapply(p_vec, function(p) emp_vario(data = data, p = p))
emst_list <- lapply(p_vec, function(p) emst(data = data, p = p, method = "vario")$graph)

tree_err_MST  <- mapply(G_tree_err, G_list, emst_list)
tree_err_GICS <- vapply(G_list, G_tree_err, numeric(1), tree = GICS_tree)

##### Plot ---------------------------------------------------------------------------
draw_err <- function() {
  par(mar = c(4, 6, 1.6, 1.5), mgp = c(2, 0.6, 0), pty = "s", cex.lab = 1.6, cex.axis = 1.3, cex = 1.3, lwd = 1)
  plot(1 - p_vec, tree_err_MST * 10^2, xlab = expression(k[tree]/n[train]), ylab = "", las = 1, pch = 1,
       ylim = range(c(tree_err_MST, tree_err_GICS) * 10^2))
  points(1 - p_vec, tree_err_GICS * 10^2, pch = 16, col = "#D55E00")
  legend("topright", c("empirical MST", "GICS tree"), pch = c(1, 16), col = c("black", "#D55E00"), bty = "n")
  mtext(expression(hat(Delta)[chi](k[tree]/n[train]) %*% 10^2), side = 2, line = 3.8, cex = 1.6)
}

draw_err()                                                                       # on screen
pdf("case_study/figures/chi_error_tree2.pdf", width = 7, height = 7, useDingbats = FALSE)
draw_err()
dev.off()
embed_fonts("case_study/figures/chi_error_tree2.pdf")
