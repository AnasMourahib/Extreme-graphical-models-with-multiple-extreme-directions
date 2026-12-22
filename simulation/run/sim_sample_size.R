# ==============================================================================
# Effect of the sample size n (Figure "score_sample_size" of the simulation study),
# d = 10, k_pair = 0.05 n.
#
# One repetition per call:
#   Rscript simulation/run/sim_sample_size.R <seed>
# with seed = 1, ..., 300 (run from the root of the repository).
# Output: simulation/results/sample_size/result_<seed>.rds
#
# WARNING: long computation (13 sample sizes, cross-validation over 30 beta values
# for each); the paper uses 300 repetitions on a cluster
# (see simulation/run/submit_sample_size.sh).
# ==============================================================================

args <- commandArgs(trailingOnly = TRUE)
seed <- as.integer(args[1])

source(file.path("simulation", "run", "common.R"))

d <- 10
size <- c(c(200, 300, 400, 500), seq(1000, 5000, by = 500))
lsize <- length(size)
p_oracle <- size^(0.3) / size           # k_tree / n = 1 - n^(-0.7)
kn <- 0.05                              # k_pair / n

main_estim_forest_N <- function(seed) {
  set.seed(seed)
  truth <- simulate_truth(d)
  initial <- c(runif(1, min = 0.1, max = 0.9), runif(1, min = 0.2, max = 1))
  Grid_points_A <- matrix(runif(q * 2, min = 0, max = 1), nrow = q, ncol = 2)

  cl <- start_cluster()
  on.exit(stopCluster(cl), add = TRUE)
  MST_score <- SHD_score <- SRR_score <- EDS_score <- SRR_EDS_score <- rep(0, lsize)
  res <- list()
  for (i in 1:lsize) {
    Ni <- size[i]
    data <- simulate_data(Ni, truth, d)
    MST <- wrapp_emst(data = data, p = p_oracle[i])
    MST_score[i] <- is_included(MST, truth$true_forest)
    fit <- fit_and_score(data, MST, beta_grid(Ni * kn), Ni * kn, initial, Grid_points_A, cl,
                         truth$true_forest, truth$true_extr_directions, d)
    res[[i]] <- fit$estimation
    SHD_score[i] <- fit$SHD
    SRR_score[i] <- fit$SRR
    EDS_score[i] <- fit$EDS
    SRR_EDS_score[i] <- fit$SRR_EDS
  }
  list("vec_a" = truth$vec_a, "vec_Gamma" = truth$vec_Gamma, "forest_graph" = truth$true_forest,
       "result" = res, "SHD" = SHD_score, "SRR" = SRR_score, "EDS" = EDS_score,
       "SRR_EDS" = SRR_EDS_score, "MST_recovery" = MST_score)
}

result <- main_estim_forest_N(seed)
save_result(result, file.path(results_root, "sample_size"), seed)
