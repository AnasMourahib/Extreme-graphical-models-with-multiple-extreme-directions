# ==============================================================================
# Shared set-up for the three simulation studies (Appendix "Simulation study").
# Sourced by sim_tail_fraction.R, sim_sample_size.R and sim_dimension.R, which
# are run from the root of the repository.
# ==============================================================================

library(parallel)
library(mev)
library(tailDepFun)
library(graphicalExtremes)
library(igraph)
library(mvtnorm)
library(copula)
library(matrixcalc)

source(file.path("simulation", "R", "helper_functions.R"))

# Folder for the results: simulation/results by default (the stored results of the paper).
# Set the environment variable SIM_RESULTS_DIR (e.g. simulation/results_test) to write elsewhere.
results_root <- Sys.getenv("SIM_RESULTS_DIR", unset = file.path("simulation", "results"))

# Settings common to the three studies
pen <- 0.2        # penalization exponent alpha
q <- 50           # number of bivariate grid points c_1, ..., c_q
n_workers <- 9    # parallel workers for the cross-validation over the beta grid

# Grid of beta values: 30 values, log-spaced over two decades, centred at 0.1 / sqrt(k_pair)
beta_grid <- function(k_pair) {
  0.1 / sqrt(k_pair) * 10^seq(-1, 1, length.out = 30)
}

# Parallel cluster with the functions used by the bivariate estimation
start_cluster <- function() {
  cl <- makeCluster(n_workers)
  clusterExport(cl, varlist = c("main", "stdf_HR", "stdf_mix_HR", "stdf_HR_r", "stdfEmp", "loss_function",
                                "minimization", "estim_within_edge", "param_estim", "cross_validation"),
                envir = .GlobalEnv)
  cl
}

# Fit Algorithm 1 on `data` starting from the spanning tree `MST`, and compute the
# structural Hamming distance (SHD), the extreme directions recovery distance (EDS)
# and their 0/1 versions (SRR, SRR_EDS) against the true forest.
fit_and_score <- function(data, MST, lambda_grid, k_pair, initial, Grid_points_A, cl,
                          true_forest, true_extr_directions, d) {
  estimation <- main(data, Grid_points_A, lambda_grid, k_pair, start = initial, pen_exp = pen, cl,
                     estim_tree = MST)
  estim_forest <- estimation$`estimated forest`
  estim_vec_a <- estimation$`estimated parameters`[, 1]
  estim_vec_a <- estim_vec_a[which(estim_vec_a > 0)]
  estim_trees_weights <- Construct_list_TreesWeights(estim_forest, estim_vec_a, d)
  estim_extr_directions <- extr_directions_forest(estim_trees_weights$Trees, estim_trees_weights$Weights)
  list(estimation = estimation,
       SHD = SHD(true_forest, estim_forest),
       SRR = SRR(true_forest, estim_forest),
       EDS = EDS(true_extr_directions, estim_extr_directions),
       SRR_EDS = SRR_EDS(true_extr_directions, estim_extr_directions))
}

# Random forest with at most 5 nodes per component, edge coefficients and true extreme directions
simulate_truth <- function(d) {
  forest_structure <- generate_forest(d)
  true_forest <- forest_structure$forest
  trees_true_forest <- get_trees(true_forest)
  sizes <- sapply(trees_true_forest, vcount)
  coeffs <- simulate_edge_coeffs(sizes)
  list(true_forest = true_forest, trees = trees_true_forest, vec_a = coeffs$vec_a,
       vec_Gamma = coeffs$vec_Gamma,
       true_extr_directions = extr_directions_forest(trees_true_forest, coeffs$vec_a))
}

# Sample of size N: mixture HR forest (unit Frechet margins) plus independent Frechet(2) noise
simulate_data <- function(N, truth, d) {
  X <- N_generate_mix_HR_forest(N, truth$trees, truth$vec_a, truth$vec_Gamma, d)
  Noise <- Noise_simulator(N, d, shape = 2)
  X + Noise
}

save_result <- function(result, out_dir, seed) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  saveRDS(result, file = file.path(out_dir, paste0("result_", seed, ".rds")))
}
