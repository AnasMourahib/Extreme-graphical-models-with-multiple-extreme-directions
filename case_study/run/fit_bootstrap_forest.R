# ==============================================================================
# Case study: US equity sectors, Treasuries and gold (15 nodes)
#
#   0. Configuration          <- the only section to edit (tree, settings, B)
#   1. Packages and functions
#   2. Data (training residuals 2006-2021, test residuals 2022-2026)
#   3. Tree (GICS or MST, chosen in the configuration)
#   4. Diagnostics: choice of k_tree, MST vs GICS   (interactive sessions only)
#   5. Starting values and grids
#   6. Choice of k_pair and fit of the mixture HR model
#   7. Bootstrap: refit the mixture HR forest and the HR tree
#
# Run from the root of the repository, interactively or on a cluster with
#   Rscript case_study/run/fit_bootstrap_forest.R <TREE_TYPE> <KN_MST> <b_start> <b_end>
#   e.g. Rscript case_study/run/fit_bootstrap_forest.R MST 0.15 1 25     (tree T_0.15)
#        Rscript case_study/run/fit_bootstrap_forest.R MST 0.015 1 25    (tree T_0.015)
#        Rscript case_study/run/fit_bootstrap_forest.R GICS 0 1 25       (tree T_GICS; KN_MST not used)
# Each bootstrap sample is saved in its own file, so the samples can be split
# over several jobs (see run/submit_forest.sh). Samples whose file exists are skipped.
# The probabilities of the footprints are computed afterwards from the saved
# parameters (run/python/failure_patterns_99_95.py).
# ==============================================================================


##### 0. Configuration ----------------------------------------------------------
TREE_TYPE  <- "MST"        # "GICS" (economic tree) or "MST" (estimated from the data)
KN_MST     <- 0.15         # k/n for the MST (used only if TREE_TYPE == "MST")
K_TREE     <- 0.985         # quantile level for the starting values of Gamma
P_HR       <- 0.95          # quantile level of the empirical variogram for the HR benchmark
PEN        <- 0.4           # penalty exponent
Q_VALUES   <- seq(0.80, 0.99, length.out = 50)   # candidate levels for k_pair
RUN_KPAIR  <- FALSE         # TRUE: rerun the k_pair selection; FALSE: load the saved result
B_START    <- 1             # bootstrap samples b_start, ..., b_end
B_END      <- 100
SEED       <- 7             # sample b uses seed SEED + b (reproducible across jobs)
N_WORKERS  <- max(1, as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "6")) - 1)   # cores requested minus one for the main R process
# command-line arguments override the configuration: TREE_TYPE KN_MST b_start b_end
args <- commandArgs(trailingOnly = TRUE)
if (length(args) >= 1) TREE_TYPE <- args[1]
if (length(args) >= 2) KN_MST <- as.numeric(args[2])
if (length(args) >= 4) { B_START <- as.integer(args[3]); B_END <- as.integer(args[4]) }
stopifnot(TREE_TYPE %in% c("GICS", "MST"))

# Results go to case_study/results by default (the stored results of the paper); set the
# environment variable CASE_RESULTS_DIR (e.g. case_study/results_test) to write elsewhere.
DATA_DIR    <- file.path("case_study", "data")
RESULTS_DIR <- file.path(Sys.getenv("CASE_RESULTS_DIR", unset = file.path("case_study", "results")),
                         if (TREE_TYPE == "MST") paste0("MST_tree_kn", KN_MST) else "GICS_tree")
FIG_DIR     <- file.path("case_study", "figures")
BOOT_DIR    <- file.path(RESULTS_DIR, "bootstrap")
for (dir in c(RESULTS_DIR, FIG_DIR, BOOT_DIR)) dir.create(dir, recursive = TRUE, showWarnings = FALSE)

indices <- c("SP500", "Technology", "Energy", "Financials", "Health", "Staples",
             "Treasury", "MSFT", "XOM", "HAL", "KRE", "JNJ", "BIIB", "Gold", "NEM")

cat("Tree:", TREE_TYPE, "| bootstrap samples", B_START, "to", B_END, "| results in", RESULTS_DIR, "\n")


##### 1. Packages and functions -------------------------------------------------
library(parallel); library(mev);  library(graphicalExtremes)
library(igraph); library(mvtnorm); library(matrixcalc); library(xts)

source(file.path("case_study", "R", "helper_functions.R"))

CLUSTER_FUNCTIONS <- c("main", "stdf_HR", "stdf_mix_HR", "stdf_HRd", "stdf_mix_HRd", "stdf_HR_r", "stdfEmp",
                       "loss_function", "minimization", "estim_within_edge", "param_estim", "cross_validation")

# Tree used for estimation: vertex i = column i of data
build_tree <- function(tree_type, data, tree_edges = NULL, kn_mst = NULL) {
  if (tree_type == "GICS") {
    e <- cbind(match(tree_edges$parent, colnames(data)), match(tree_edges$child, colnames(data)))
    stopifnot(!anyNA(e))
    tree <- igraph::make_graph(as.vector(t(e)), n = ncol(data), directed = FALSE)
  } else {
    tree <- emst(data, p = 1 - kn_mst, method = "vario")$graph
  }
  stopifnot(igraph::is_tree(tree), igraph::vcount(tree) == ncol(data))
  tree
}

edge_labels <- function(tree, node_names) {
  e <- igraph::as_edgelist(tree, names = FALSE)
  paste(node_names[e[, 1]], node_names[e[, 2]], sep = " - ")
}

# Starting values: a = 0.7 on every edge, Gamma from the empirical variogram on the tree edges
make_initial <- function(data, tree, p) {
  e <- igraph::as_edgelist(tree, names = FALSE)
  G <- emp_vario(data = data, p = p)
  cbind(rep(0.7, nrow(e)), G[e])
}

# Evaluation grid: q points with two non-zero entries; a share edge_share of them on tree edges
make_evaluation_grid <- function(d, q = 50, seed = 11, edges = NULL, edge_share = 0.5) {
  set.seed(seed)
  grid <- matrix(0, nrow = q, ncol = d)
  n_edge <- if (is.null(edges)) 0 else round(edge_share * q)
  for (m in seq_len(q)) {
    J <- if (m <= n_edge) edges[sample.int(nrow(edges), 1), ] else sample.int(d, 2)
    grid[m, J] <- runif(2)
  }
  grid
}

# Choice of k_pair: stdf loss on the evaluation grid, for each candidate level q
fit_mixHR_stdf_loss <- function(data, Grid_points_A, Grid_points_evaluation, initial, q_values, pen, tree, n_workers) {
  data <- as.matrix(data); N <- nrow(data); R <- apply(data, 2, rank)
  cl <- parallel::makeCluster(n_workers); on.exit(parallel::stopCluster(cl), add = TRUE)
  parallel::clusterExport(cl, CLUSTER_FUNCTIONS, envir = .GlobalEnv)
  results <- vector("list", length(q_values))
  for (s in seq_along(q_values)) {
    q <- q_values[s]; k <- round(N * (1 - q))
    lambda_grid <- 1 / sqrt(k) * 10^seq(-3, 1, length.out = 40)
    estimation <- main(data = data, grid = Grid_points_A, lambda_grid = lambda_grid, k = k, start = initial,
                       pen_exp = pen, cl = cl, estim_tree = tree, use_threshold = FALSE)
    params <- extract_result(estimation, tree = tree)
    empirical_stdf <- vapply(seq_len(nrow(Grid_points_evaluation)), function(m) stdfEmp(R, k, Grid_points_evaluation[m, ]), numeric(1))
    fitted_stdf    <- vapply(seq_len(nrow(Grid_points_evaluation)), function(m) stdf_mix_HRd(Grid_points_evaluation[m, ], params$A, params$Gamma), numeric(1))
    loss <- sum((empirical_stdf - fitted_stdf)^2)
    results[[s]] <- list(q = q, k = k, loss = loss, empirical_stdf = empirical_stdf, fitted_stdf = fitted_stdf,
                         A = params$A, Gamma = params$Gamma, extreme_directions = params$extreme_directions, estimation = estimation)
    cat("q =", q, "| k/n =", 1 - q, "| k =", k, "| STDF loss =", loss, "\n")
  }
  summary <- data.frame(q = q_values, tail_probability = 1 - q_values,
                        k = vapply(results, `[[`, numeric(1), "k"), loss = vapply(results, `[[`, numeric(1), "loss"))
  best <- which.min(summary$loss)
  list(summary = summary, q_optim = summary$q[best], kn_optim = summary$tail_probability[best],
       k_optim = summary$k[best], best_result = results[[best]], results = results)
}

# One bootstrap sample: refit the mixture HR forest and the HR tree
bootstrap_one <- function(b, data, tree, Grid_points_A, kn, pen, k_tree, p_hr, seed, cl) {
  set.seed(seed + b)
  N <- nrow(data); d <- ncol(data); k <- round(kn * N)
  lambda_grid <- 1 / sqrt(k) * 10^seq(-3, 1, length.out = 40)
  boot <- data[sample.int(N, N, replace = TRUE), , drop = FALSE]

  # mixture HR
  estimation <- main(data = boot, grid = Grid_points_A, lambda_grid = lambda_grid, k = k,
                     start = make_initial(boot, tree, k_tree), pen_exp = pen, cl = cl,
                     estim_tree = tree, use_threshold = FALSE)
  params <- extract_result(estimation, tree = tree)

  # HR tree benchmark on the same tree
  HR_Gamma <- complete_Gamma(Gamma = emp_vario(data = boot, p = p_hr), graph = tree)


  list(b = b, parameters = estimation$`estimated parameters`, A = params$A, Gamma = params$Gamma, HR_Gamma = HR_Gamma,
       extreme_directions = lapply(params$extreme_directions, function(J) colnames(data)[J]))
}


##### 2. Data -------------------------------------------------------------------
garch_2021 <- readRDS(file.path(DATA_DIR, "garch_2021.rds"))              # GARCH fitted on 2006-2021
tree_edges <- read.csv(file.path(DATA_DIR, "economic_tree.csv"))

data <- as.matrix(zoo::coredata(garch_2021$Z[, indices]))                 # training residuals
colnames(data) <- indices
d <- ncol(data); N <- nrow(data)



##### 3. Tree ---------------------------------------------------------------------
tree       <- build_tree(TREE_TYPE, data, tree_edges = tree_edges, kn_mst = KN_MST) ###If TREE_TYPE = GICS , then kn_MST is not used
edges      <- igraph::as_edgelist(tree, names = FALSE)
edge_names <- edge_labels(tree, indices)
saveRDS(tree, file.path(RESULTS_DIR, "tree.rds"))


##### 4. Diagnostics: choice of k_tree, MST vs GICS (interactive only) -----------
if (interactive()) {
  GICS_tree <- build_tree("GICS", data, tree_edges = tree_edges)
  G_tree_err <- function(G, tree) {
    chi <- Gamma2chi(G); chi_compl <- Gamma2chi(complete_Gamma(Gamma = G, graph = tree))
    mean((chi[upper.tri(chi)] - chi_compl[upper.tri(chi)])^2)
  }
  p_vec <- seq(0.8, 0.99, length.out = 150)
  emst_list <- lapply(p_vec, function(p) emst(data = data, p = p, method = "vario")$graph)
  G_list    <- lapply(p_vec, function(p) emp_vario(data = data, p = p))
  tree_err_MST  <- mapply(G_tree_err, G_list, emst_list)
  tree_err_GICS <- vapply(G_list, G_tree_err, numeric(1), tree = GICS_tree)

  grDevices::pdf(file.path(FIG_DIR, "chi_error_tree.pdf"), width = 7, height = 7, useDingbats = FALSE)
  par(mar = c(4, 6, 1.6, 1.5), mgp = c(2, 0.6, 0), pty = "s", cex.lab = 1.6, cex.axis = 1.3, cex = 1.3)
  plot(1 - p_vec, tree_err_MST * 100, xlab = expression(k[tree]/n), ylab = "", las = 1, pch = 1,
       ylim = range(c(tree_err_MST, tree_err_GICS) * 100))
  points(1 - p_vec, tree_err_GICS * 100, pch = 16, col = "#D55E00")
  legend("topright", c("empirical MST", "GICS tree"), pch = c(1, 16), col = c("black", "#D55E00"), bty = "n")
  mtext(expression(hat(Delta)[1*","*chi](k[tree]/n) %*% 10^2), side = 2, line = 3.8, cex = 1.6)
  grDevices::dev.off()

  MST <- emst(data, p = K_TREE, method = "vario")$graph
  cat("Edges shared by MST and GICS tree:", igraph::ecount(igraph::intersection(MST, GICS_tree)), "of", d - 1, "\n")
  print(setdiff(edge_labels(MST, indices), edge_labels(GICS_tree, indices)))
}


##### 5. Starting values and grids ----------------------------------------------
initial <- make_initial(data, tree, K_TREE)
Grid_points_evaluation <- make_evaluation_grid(d = d, q = 50, seed = 11, edges = edges)
set.seed(7)
Grid_points_A <- matrix(runif(50 * 2), nrow = 50, ncol = 2)


##### 6. Choice of k_pair and fit of the mixture HR model ------------------------
kpair_file <- file.path(RESULTS_DIR, "choice_kpair_stdf.rds")
stored_kpair <- file.path("case_study", "results", basename(RESULTS_DIR), "choice_kpair_stdf.rds")
if (!RUN_KPAIR && !file.exists(kpair_file) && file.exists(stored_kpair)) kpair_file <- stored_kpair   # test runs reuse the stored k_pair selection
if (RUN_KPAIR || !file.exists(kpair_file)) {
  comparison_stdf <- fit_mixHR_stdf_loss(data, Grid_points_A, Grid_points_evaluation, initial,
                                         q_values = Q_VALUES, pen = PEN, tree = tree, n_workers = N_WORKERS)
  saveRDS(comparison_stdf, kpair_file)
} else {
  comparison_stdf <- readRDS(kpair_file)
}
best_fit <- comparison_stdf$best_result
KN_PAIR  <- comparison_stdf$kn_optim
cat("Selected k_pair/n:", KN_PAIR, "\n")

edge_table <- data.frame(edge  = edge_names,
                         a     = round(best_fit$estimation$`estimated parameters`[, 1], 3),
                         Gamma = round(best_fit$estimation$`estimated parameters`[, 2], 3))
print(edge_table[order(edge_table$a), ])

if (interactive()) {
  plot(comparison_stdf$summary$tail_probability, comparison_stdf$summary$loss, type = "b", pch = 16,
       col = "#0072B2", xlab = expression(k[pair]/n), ylab = "STDF loss", las = 1)
  plot_estimated_tree(tree = tree, parameters = best_fit$estimation$`estimated parameters`,
                      indices = indices, parameter_col = 1)
}


##### 7. Bootstrap --------------------------------------------------------------
# The tree is kept fixed (estimated once on the real data); each sample refits both models.
cl <- parallel::makeCluster(N_WORKERS)
parallel::clusterExport(cl, CLUSTER_FUNCTIONS, envir = .GlobalEnv)

for (b in B_START:B_END) {
  out_file <- file.path(BOOT_DIR, sprintf("boot_%03d.rds", b))
  if (file.exists(out_file)) next                                    # already done (e.g. job restarted)
  res <- bootstrap_one(b, data = data, tree = tree, Grid_points_A = Grid_points_A,
                       kn = KN_PAIR, pen = PEN, k_tree = K_TREE, p_hr = 1-KN_PAIR, seed = SEED, cl = cl)
  saveRDS(res, out_file)
  cat("Bootstrap", b, "done\n")
}
parallel::stopCluster(cl)

# Combine all samples (once all jobs have finished):
# boot_files   <- list.files(BOOT_DIR, pattern = "^boot_.*\\.rds$", full.names = TRUE)
# bootstrap_results <- lapply(boot_files, readRDS)