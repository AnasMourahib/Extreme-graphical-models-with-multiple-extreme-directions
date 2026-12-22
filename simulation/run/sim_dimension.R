# ==============================================================================
# Effect of the dimension d and computation time (Figure "scores_dimension" and the
# table of computation times of the simulation study), n = 5000, k_pair = 250.
#
# One repetition per call:
#   Rscript simulation/run/sim_dimension.R <seed>
# with <seed> an integer (run from the root of the repository).
# Output: simulation/results/dimension/result_<seed>.rds
#
# WARNING: long computation (about 15 minutes of estimation alone per repetition
# with 9 workers, mostly for d = 100, 150, 200); the paper uses 297 repetitions
# on a cluster (see simulation/run/submit_dimension.sh).
# The computation times depend on the machine.
# ==============================================================================

args <- commandArgs(trailingOnly = TRUE)
seed <- as.integer(args[1])

source(file.path("simulation", "run", "common.R"))

N <- 5000
dimension <- c(5, 10, 15, 50, 100, 150, 200)
ldimension <- length(dimension)
p_oracle <- N^(0.3) / N                 # k_tree / n = 1 - n^(-0.7)
kn <- 0.05                              # k_pair / n, so k_pair = 250
lambda_grid <- beta_grid(N * kn)

main_estim_forest_d <- function(seed) {
  set.seed(seed)
  cl <- start_cluster()
  on.exit(stopCluster(cl), add = TRUE)
  SHD_score <- EDS_score <- MST_score <- time_score <- rep(0, ldimension)
  for (i in 1:ldimension) {
    di <- dimension[i]
    print(paste0("This is the dimension ", di))
    truth <- simulate_truth(di)
    initial <- c(runif(1, min = 0.1, max = 0.9), runif(1, min = 0.2, max = 1))
    Grid_points_A <- matrix(runif(q * 2, min = 0, max = 1), nrow = q, ncol = 2)
    data <- simulate_data(N, truth, di)
    MST <- wrapp_emst(data = data, p = p_oracle)
    MST_score[i] <- is_included(MST, truth$true_forest)
    # the time covers Algorithm 1 only (main()), as in the paper
    time_score[i] <- system.time({
      estimation <- main(data, Grid_points_A, lambda_grid, N * kn, start = initial, pen_exp = pen, cl,
                         estim_tree = MST)
    })["elapsed"]
    estim_forest <- estimation$`estimated forest`
    estim_vec_a <- estimation$`estimated parameters`[, 1]
    estim_vec_a <- estim_vec_a[which(estim_vec_a > 0)]
    estim_trees_weights <- Construct_list_TreesWeights(estim_forest, estim_vec_a, di)
    estim_extr_directions <- extr_directions_forest(estim_trees_weights$Trees, estim_trees_weights$Weights)
    SHD_score[i] <- SHD(truth$true_forest, estim_forest)
    EDS_score[i] <- EDS(truth$true_extr_directions, estim_extr_directions)
  }
  list("SHD" = SHD_score, "EDS" = EDS_score, "MST_recovery" = MST_score, "time" = time_score)
}

result <- main_estim_forest_d(seed)
save_result(result, file.path(results_root, "dimension"), seed)
