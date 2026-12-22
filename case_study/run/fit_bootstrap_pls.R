# ==============================================================================
# PLS fit (mixture HR, no graph) for the equity study: fit on the training
# residuals with cross-validation, and bootstrap refits.
# Penalized least-squares estimator of Mourahib et al. (code in case_study/pls/, copied from
# the authors' public implementation; link withheld for anonymous review).
# Run from the root of this repository, after compiling the C code once:
#   R CMD SHLIB -o case_study/pls/src/main.so case_study/pls/src/main.c
#
# Modes (first command-line argument):
#   Rscript case_study/run/fit_bootstrap_pls.R fit                            fit on the training residuals
#                                                                             (CV over lambda and the number of columns)
#   Rscript case_study/run/fit_bootstrap_pls.R boot <b_start> <b_end> fixed   bootstrap refits with lambda and the number
#                                                                             of columns fixed from the training fit (paper)
#   Rscript case_study/run/fit_bootstrap_pls.R boot <b_start> <b_end> cv      bootstrap refits with CV in every sample
# ==============================================================================

library(tailDepFun)  # stdfEmp, selectGrid
library(zoo)

source(file.path("case_study", "pls", "R", "helper_functions.R"))
source(file.path("case_study", "pls", "R", "estimation.R"))
dll_path <- file.path("case_study", "pls", "src", paste0("main", .Platform$dynlib.ext))
dyn.load(dll_path)


##### 0. Configuration ----------------------------------------------------------
# Results go to case_study/results/mix_HR_unstructure by default (the stored results of the paper);
# set the environment variable CASE_RESULTS_DIR (e.g. case_study/results_test) to write elsewhere.
DATA_DIR    <- file.path("case_study", "data")
RESULTS_DIR <- file.path(Sys.getenv("CASE_RESULTS_DIR", unset = file.path("case_study", "results")), "mix_HR_unstructure")
BOOT_DIR    <- file.path(RESULTS_DIR, "bootstrap")
for (dir in c(RESULTS_DIR, BOOT_DIR)) dir.create(dir, recursive = TRUE, showWarnings = FALSE)

KN           <- 0.138                        # k_pair/n, as selected for the mixture HR forest
P_PEN        <- 0.4                          # penalty exponent
NUM_CLASS    <- 5                            # cross-validation folds (one worker each)
MAX_NUM_COL  <- 20                           # largest number of columns tried
MAXIT_CV     <- 100                          # iterations of each fit inside the cross-validation
N_LAMBDA     <- 10                           # number of penalty values in the CV
GAMMA_PARAM  <- "cholesky"                   # variogram parametrized through a Cholesky factor (always valid)
GAMMA_START_P <- 0.985                       # quantile level of the empirical variogram used as starting value of Gamma
N_PER_PAIR   <- 3                            # fitting grid: points per pair (105 pairs x 3 = 315 points)
SEED         <- 7                            # bootstrap sample b uses seed SEED + b


##### 1. Data -------------------------------------------------------------------
indices <- c("SP500", "Technology", "Energy", "Financials", "Health", "Staples",
             "Treasury", "MSFT", "XOM", "HAL", "KRE", "JNJ", "BIIB", "Gold", "NEM")

garch_2021 <- readRDS(file.path(DATA_DIR, "garch_2021.rds"))              # GARCH fitted on 2006-2021

data <- as.matrix(zoo::coredata(garch_2021$Z[, indices]))                 # training residuals
colnames(data) <- indices
d <- ncol(data); N <- nrow(data)


##### 2. Grids (fixed, the same for all fits) -----------------------------------
# Fitting grid: N_PER_PAIR points of the bivariate grid for each of the d(d-1)/2 pairs
set.seed(11)
full_grid <- selectGrid(cst = c(0, 0.25, 0.5, 0.75, 1), d = d, nonzero = 2)
pair_id <- apply(full_grid, 1, function(x) paste(which(x > 0), collapse = "-"))
Grid_points <- full_grid[unlist(lapply(split(seq_len(nrow(full_grid)), pair_id), sample, size = N_PER_PAIR)), ]


##### 3. Functions ----------------------------------------------------------------
# PLS fit with cross-validation over the penalty and the number of columns
# Starting value of Gamma: empirical variogram of X, as the upper triangle row by row
gamma_start <- function(X) {
  G <- empirical_variogram(X, p = GAMMA_START_P)
  t(G)[lower.tri(G)]
}

fit_with_cv <- function(X, k, seed) {
  lambda_grid <- (1 / sqrt(k)) * 10^seq(-4, 0, length.out = N_LAMBDA)
  cl <- make_pls_cluster(NUM_CLASS, dll_path)
  on.exit(parallel::stopCluster(cl), add = TRUE)
  main_oversteps_path_fold(lambda_grid = lambda_grid, grid = Grid_points, type = "SSR_row_HR",
                           k = k, p = P_PEN, num_class = NUM_CLASS, cl = cl, X = X,
                           max_num_col = MAX_NUM_COL, task = NULL, seed = seed,
                           maxit_cv = MAXIT_CV, maxit_final = 1000,
                           cv_tolerance = 0.001, use_cv_tolerance = TRUE, refined_grid = 0,
                           type_CV = "cross_validation_path_fold2",
                           gamma_param = GAMMA_PARAM, start_dep = gamma_start(X), verbose = TRUE)
}

# PLS fit with the penalty (already scaled) and the number of columns fixed
fit_fixed <- function(X, k, lambda, num_col, seed) {
  R <- apply(X, 2, rank)
  w_total <- vapply(seq_len(nrow(Grid_points)), function(m) stdfEmp(R, k, Grid_points[m, ]), numeric(1))
  start <- as.double(t(starting_point(X, num_col)))
  param_estim_path_fold2(d = d, r = num_col, grid = Grid_points, lambda = lambda, num_col = num_col,
                         start = start, start_dep = gamma_start(X), type = "SSR_row_HR", p = P_PEN, w = w_total,
                         task = NULL, seed = seed, maxit = 1000, gamma_param = GAMMA_PARAM)
}

named_parameters <- function(A, Gamma) {
  rownames(A) <- indices; dimnames(Gamma) <- list(indices, indices)
  list(A = A, Gamma = Gamma, extreme_directions = lapply(extract_signatures(A), function(J) indices[J]))
}


##### 4. Run ----------------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args) >= 1) args[1] else "fit"
k <- round(KN * N)
FIT_FILE <- file.path(RESULTS_DIR, "PLS_fit_training.rds")

if (mode == "fit") {
  cat("k_pair/n =", KN, "| k =", k, "| fitting points =", nrow(Grid_points), "\n")
  t0 <- Sys.time()
  fit <- fit_with_cv(data, k, SEED)
  run_time <- difftime(Sys.time(), t0, units = "hours")
  cat("Number of columns =", fit$num_col, "| lambda =", fit$lambda_optim, "| time =", format(run_time), "\n")
  saveRDS(c(list(kn = KN, k = k, num_col = fit$num_col, lambda_optim = fit$lambda_optim, run_time = run_time, fit = fit),
            named_parameters(fit$Estimation$pls_matrix, fit$Estimation$pls_dep)), FIT_FILE)
}

if (mode == "boot") {
  b_start <- as.integer(args[2]); b_end <- as.integer(args[3])
  boot_mode <- if (length(args) >= 4) args[4] else "fixed"
  stopifnot(boot_mode %in% c("cv", "fixed"))
  # lambda and the number of columns of the training fit; without the training fit file, take them from a
  # stored bootstrap sample of the paper (r* = 9 columns, lambda = 2.66e-5)
  training_fit <- if (file.exists(FIT_FILE)) readRDS(FIT_FILE) else {
    s <- readRDS(file.path("case_study", "results", "mix_HR_unstructure", "bootstrap", "boot_001_fixed.rds"))
    list(num_col = s$num_col, lambda_optim = s$lambda)
  }
  for (b in b_start:b_end) {
    set.seed(SEED + b)
    boot <- data[sample.int(N, N, replace = TRUE), , drop = FALSE]
    t0 <- Sys.time()
    if (boot_mode == "cv") {
      fit <- fit_with_cv(boot, k, SEED + b)
      A <- fit$Estimation$pls_matrix; Gamma <- fit$Estimation$pls_dep; num_col <- fit$num_col; lambda <- fit$lambda_optim
    } else {
      num_col <- training_fit$num_col; lambda <- training_fit$lambda_optim
      fit <- fit_fixed(boot, k, lambda, num_col, SEED + b)
      A <- fit$pls_matrix; Gamma <- fit$pls_dep
    }
    run_time <- difftime(Sys.time(), t0, units = "hours")
    cat("Bootstrap", b, "(", boot_mode, ") | number of columns =", num_col, "| time =", format(run_time), "\n")
    saveRDS(c(list(b = b, boot_mode = boot_mode, kn = KN, k = k, num_col = num_col, lambda = lambda,
                   run_time = run_time, fit = fit), named_parameters(A, Gamma)),
            file.path(BOOT_DIR, sprintf("boot_%03d_%s.rds", b, boot_mode)))
  }
}
