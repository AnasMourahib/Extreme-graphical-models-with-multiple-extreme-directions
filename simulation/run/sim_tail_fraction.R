# ==============================================================================
# Effect of the tail fraction k_pair / n (Figure "scoreSHD_tail_fraction" and
# "scoreEDS_tail_fraction" of the simulation study), d = 10.
#
# One repetition per call:
#   Rscript simulation/run/sim_tail_fraction.R <seed> <N>
# with seed = 1, ..., 300 and N = 500, 1000 or 5000 (run from the root of the repository).
# Output: simulation/results/tail_fraction/N<N>/result_<seed>.rds
#
# WARNING: long computation (cross-validation over 30 beta values for each of the
# 20 tail fractions); the paper uses 300 repetitions per N on a cluster
# (see simulation/run/submit_tail_fraction.sh).
# ==============================================================================

args <- commandArgs(trailingOnly = TRUE)
seed <- as.integer(args[1])
N <- as.integer(args[2])

source(file.path("simulation", "run", "common.R"))

d <- 10
p_oracle <- N^(0.3) / N                 # k_tree / n = 1 - n^(-0.7)
kn <- seq(0.01, 0.2, by = 0.01)         # tail fractions k_pair / n
if (N == 500) kn <- seq(0.02, 0.2, by = 0.01)   # for n = 500, k_pair / n = 0.01 (k_pair = 5) is not used
lkn <- length(kn)

main_estim_forest_kn <- function(seed) {
  set.seed(seed)
  truth <- simulate_truth(d)
  initial <- c(runif(1, min = 0.1, max = 0.9), runif(1, min = 0.2, max = 1))
  Grid_points_A <- matrix(runif(q * 2, min = 0, max = 1), nrow = q, ncol = 2)
  data <- simulate_data(N, truth, d)
  MST <- wrapp_emst(data = data, p = p_oracle)
  is_included_score <- is_included(MST, truth$true_forest)

  cl <- start_cluster()
  on.exit(stopCluster(cl), add = TRUE)
  SHD_score <- SRR_score <- EDS_score <- SRR_EDS_score <- rep(0, lkn)
  res <- list()
  for (i in 1:lkn) {
    print(paste0("The value of tail fraction is ", kn[i]))
    fit <- fit_and_score(data, MST, beta_grid(N * kn[i]), N * kn[i], initial, Grid_points_A, cl,
                         truth$true_forest, truth$true_extr_directions, d)
    res[[i]] <- fit$estimation
    SHD_score[i] <- fit$SHD
    SRR_score[i] <- fit$SRR
    EDS_score[i] <- fit$EDS
    SRR_EDS_score[i] <- fit$SRR_EDS
  }
  list("vec_a" = truth$vec_a, "vec_Gamma" = truth$vec_Gamma, "forest_graph" = truth$true_forest,
       "result" = res, "SHD" = SHD_score, "SRR" = SRR_score, "EDS" = EDS_score,
       "SRR_EDS" = SRR_EDS_score, "MST_recovery" = is_included_score)
}

result <- main_estim_forest_kn(seed)
save_result(result, file.path(results_root, "tail_fraction", paste0("N", N)), seed)
