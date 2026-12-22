# Section 1: model_estimation_helpers

wrapp_emst <- function(data, p) {
  if (!exists("data2mpareto", mode = "function")) {
    stop("Function 'data2mpareto()' must be available before calling wrapp_emst().")
  }
  
  if (!exists("emst", mode = "function")) {
    stop("Function 'emst()' must be available before calling wrapp_emst().")
  }
  
  Y <- data2mpareto(
    data = data,
    p = p
  )
  
  emst_fit <- emst(
    data = Y,
    method = "vario"
  )
  
  emst_fit$graph
}


# ==============================================================================
# B. STABLE TAIL DEPENDENCE FUNCTIONS
# ==============================================================================

#' Bivariate Hüsler--Reiss stable tail dependence function
#'
#' @param x Numeric vector of length two with positive entries.
#' @param Gamma Nonnegative scalar variogram parameter.
#'
#' @return Numeric scalar value of the stable tail dependence function.
stdf_HR <- function(x, Gamma) {
  cdf1 <- stats::pnorm(
    log(x[1L] / x[2L]) + Gamma / 2,
    sd = sqrt(Gamma)
  )
  
  cdf2 <- stats::pnorm(
    log(x[2L] / x[1L]) + Gamma / 2,
    sd = sqrt(Gamma)
  )
  
  x[1L] * cdf1 + x[2L] * cdf2
}


#' Mixture Hüsler--Reiss stable tail dependence function
#'
#' @param x Numeric vector, typically of length two.
#' @param a Mixture coefficient.
#' @param result_HR Value of the Hüsler--Reiss stable tail dependence function
#'   evaluated at x.
#'
#' @return Numeric scalar value of the mixture stable tail dependence function.
stdf_mix_HR <- function(x, a, result_HR) {
  (1 - a) * sum(x) + a * result_HR
}


#' Alternative parameterization of the Hüsler--Reiss STDF
#'
#' @param x Numeric vector of length two with positive entries.
#' @param r Positive scalar dependence parameter.
#'
#' @return Numeric scalar value of the stable tail dependence function.
stdf_HR_r <- function(x, r) {
  cdf1 <- stats::pnorm(
    (1 / r) + (1 / 2) * r * log(x[1L] / x[2L])
  )
  
  cdf2 <- stats::pnorm(
    (1 / r) + (1 / 2) * r * log(x[2L] / x[1L])
  )
  
  x[1L] * cdf1 + x[2L] * cdf2
}


# ==============================================================================
# C. PENALIZED EDGE-WISE ESTIMATION
# ==============================================================================

#' Penalized loss for one edge
#'
#' @param Gamma Scalar variogram parameter.
#' @param a Scalar mixture coefficient.
#' @param w Numeric vector of empirical STDF values at the grid points.
#' @param grid Numeric matrix whose rows are bivariate evaluation points.
#' @param q Number of grid points used in the loss.
#' @param lambda Nonnegative penalization parameter.
#' @param pen_exp Positive exponent in the penalty.
#'
#' @return Numeric scalar loss value.
loss_function <- function(
    Gamma,
    a,
    w,
    grid,
    q,
    lambda,
    pen_exp
) {
  if (Gamma < 0) {
    return(10^16)
  }
  
  HR_grid <- apply(
    grid,
    1L,
    function(x) {
      stdf_HR(
        x,
        Gamma = Gamma
      )
    }
  )
  
  intermediate_vector <- vapply(
    seq_len(q),
    function(m) {
      (
        w[m] - stdf_mix_HR(
          grid[m, ],
          a,
          HR_grid[m]
        )
      )^2
    },
    numeric(1L)
  )
  
  penalty <- lambda * (
    a^pen_exp + (1 - a)^pen_exp
  )^(1 / pen_exp)
  
  sum(intermediate_vector) + penalty
}



#' Minimize the penalized edge-wise loss
#'
#' @param start Numeric vector c(a, Gamma) containing starting values.
#' @param w Numeric vector of empirical STDF values.
#' @param grid Numeric matrix of bivariate evaluation points.
#' @param q Number of grid points.
#' @param lambda Nonnegative penalization parameter.
#' @param pen_exp Positive exponent in the penalty.
#'
#' @return Numeric vector containing the estimated parameters c(a, Gamma).
minimization <- function(
    start,
    w,
    grid,
    q,
    lambda,
    pen_exp
) {
  loss_wrapper <- function(theta) {
    a <- theta[1L]
    Gamma <- theta[2L]
    
    result <- loss_function(
      Gamma = Gamma,
      a = a,
      w = w,
      grid = grid,
      q = q,
      lambda = lambda,
      pen_exp = pen_exp
    )
    
    if (!is.finite(result)) {
      return(10^16)
    }
    
    result
  }
  
  stats::optim(
    par = start,
    fn = loss_wrapper,
    method = "L-BFGS-B",
    lower = c(0, 0.01),
    upper = c(1, 10),
    control = list(maxit = 1000)
  )$par
}


# ==============================================================================
# D. PARALLEL PENALIZATION-SELECTION WITHIN ONE EDGE
# ==============================================================================

#' Select lambda by parallel cross-validation and estimate one edge
#'
#' @param marginal_data Numeric bivariate data matrix for one candidate edge.
#' @param lambda_grid Numeric vector of candidate penalization parameters.
#' @param grid Numeric matrix of bivariate evaluation points.
#' @param k Tail sample size or number of upper-order observations used by the
#'   estimation procedure.
#' @param start Numeric vector c(a, Gamma) containing starting values.
#' @param pen_exp Positive exponent in the penalty.
#' @param cl Existing parallel cluster created by parallel::makeCluster().
#'
#' @return The result returned by param_estim() at the selected lambda.
#'
#' @details The caller is responsible for creating and stopping `cl`.
#' cross_validation() and param_estim() must be available before calling this
#' function. Functions needed by cross_validation() must also be available on
#' the workers, typically through clusterExport() in the calling workflow.
#' the workers, typically through clusterExport() in the calling workflow.
estim_within_edge <- function(marginal_data, lambda_grid, grid, k, start, pen_exp, cl,
                              use_threshold = FALSE, rel = 0.03) {
  # use_threshold = FALSE: lambda with the smallest CV score (original behaviour)
  # use_threshold = TRUE : largest lambda with score <= (1 + rel) * min(score)
  if (!exists("cross_validation", mode = "function")) stop("Function 'cross_validation()' must be available before calling estim_within_edge().")
  if (!exists("param_estim", mode = "function")) stop("Function 'param_estim()' must be available before calling estim_within_edge().")
  if (use_threshold && (!is.numeric(rel) || length(rel) != 1 || rel < 0)) stop("'rel' must be a single non-negative number.")
  
  worker_fun <- function(lambda) cross_validation(data = marginal_data, grid = grid, lambda = lambda, k = k, pen_exp = pen_exp, start = start)
  parallel::clusterExport(cl, varlist = c("cross_validation", "marginal_data", "grid", "k", "start", "pen_exp"), envir = environment())
  scores <- unlist(parallel::parLapply(cl, lambda_grid, worker_fun), use.names = FALSE)
  
  lambda_min <- lambda_grid[which.min(scores)]
  thr <- rel * min(scores, na.rm = TRUE)
  lambda_optim <- if (use_threshold) max(lambda_grid[!is.na(scores) & scores <= min(scores, na.rm = TRUE) + thr]) else lambda_min
  
  cat("Penalization parameter:\n", lambda_optim,
      if (use_threshold) paste0("\n(lambda with minimal score: ", lambda_min, ", threshold: ", 100 * rel, "% of minimal score)") else "",
      "\nGrid:\n", format(lambda_grid, digits = 16), "\nScores:\n", format(scores, digits = 16), "\n")
  
  estimate <- param_estim(marginal_data, grid, lambda = lambda_optim, k = k, start = start, pen_exp = pen_exp)
  list(estimate = estimate, lambda_optim = lambda_optim, lambda_min = lambda_min, scores = scores,
       use_threshold = use_threshold, rel = if (use_threshold) rel else NA)
}










###########Section 2 : param_estim 
#' Estimate mixture Huesler-Reiss parameters for one edge
#'
#' Computes empirical stable tail dependence function values over a
#' specified grid and estimates the mixture coefficient and variogram
#' parameter by minimizing the penalized loss.
#'
#' @param data Numeric matrix containing the bivariate observations,
#'   with observations in rows and the two variables in columns.
#' @param grid Numeric matrix whose rows contain the bivariate points
#'   at which the empirical stable tail dependence function is evaluated.
#' @param lambda Nonnegative scalar controlling the strength of the penalty.
#' @param k Positive integer representing the number of upper-order
#'   observations used to estimate the stable tail dependence function.
#' @param start Numeric vector of length two containing the initial values
#'   for the mixture coefficient and variogram parameter, respectively.
#' @param pen_exp Positive scalar specifying the exponent used in the penalty.
#'
#' @return A numeric vector of length two containing the estimated mixture
#'   coefficient and variogram parameter.
#'
#' @details The observations are first replaced by their componentwise ranks.
#'   The empirical stable tail dependence function is then evaluated at every
#'   row of `grid` using `stdfEmp()`. Finally, `minimization()` minimizes the
#'   penalized loss using these empirical values.
#'
#' @seealso `stdfEmp()`, `minimization()`, `loss_function()`
param_estim <- function(data, grid, lambda, k, start, pen_exp) {
  
  # Number of evaluation points in the grid.
  q <- nrow(grid)
  
  # Compute the componentwise ranks of the observations.
  R <- apply(data, 2, rank)
  
  # Evaluate the empirical stable tail dependence function at each
  # bivariate point in the grid.
  w <- sapply(
    1:q,
    function(m) {
      stdfEmp(
        R,
        k,
        grid[m, ]
      )
    }
  )
  
  # Minimize the penalized loss to estimate the mixture coefficient
  # and variogram parameter.
  estim <- minimization(
    start = start,
    w = w,
    grid = grid,
    q = q,
    lambda = lambda,
    pen_exp = pen_exp
  )
  
  return(estim)
}

#Part 3: Cross_validation 

#' Cross-validation score for the penalized edge-wise estimator
#'
#' Performs cross-validation to evaluate a candidate penalization parameter
#' for the mixture Hüsler--Reiss model on one edge.
#'
#' @param data Numeric matrix containing the bivariate observations, with
#'   observations in rows and the two variables in columns.
#' @param grid Numeric matrix whose rows contain the bivariate points at which
#'   the empirical stable tail dependence function is evaluated.
#' @param lambda Nonnegative scalar containing the candidate penalization
#'   parameter.
#' @param k Positive scalar representing the number of upper-order observations
#'   used to estimate the stable tail dependence function.
#' @param num_class Positive integer giving the number of cross-validation
#'   folds. The default is 10.
#' @param pen_exp Positive scalar specifying the exponent used in the penalty.
#' @param start Numeric vector of length two containing the initial values for
#'   the mixture coefficient and variogram parameter, respectively.
#'
#' @return The mean cross-validation loss across the `num_class` folds.
#'
#' @details If the sample size is not divisible by `num_class`, the effective
#'   sample size used to define the folds is reduced to the largest multiple of
#'   `num_class` below the original sample size. For each fold, the model is
#'   estimated from the training data using the candidate value `lambda` and
#'   evaluated on the test data without a penalty, that is, with `lambda = 0`.
#'
#' @seealso `stdfEmp()`, `minimization()`, `loss_function()`
cross_validation <- function(
    data,
    grid,
    lambda,
    k,
    num_class = 10,
    pen_exp,
    start = start
) {
  
  # Number of evaluation points in the grid.
  q <- nrow(grid)
  
  # Original number of observations.
  N <- nrow(data)
  
  # Retain the supplied optimization starting values.
  start <- start
  
  # Check whether the sample size is divisible by the number of folds.
  checkN <- N %% num_class
  
  # If necessary, reduce the effective sample size to a multiple of
  # the number of folds.
  if (checkN > 0) {
    N <- N - checkN
    
    cat(
      "Warning: sample size N has been reduced to",
      N,
      "\n"
    )
  }
  
  # Store one validation score for each fold.
  CV <- vector(length = num_class)
  
  # Perform cross-validation over the consecutive data folds.
  for (class_k in 1:num_class) {
    
    # Determine the first and last observation in the current test fold.
    low <- ((class_k - 1) * (N / num_class) + 1)
    up <- (class_k * (N / num_class))
    
    # Split the observations into training and test samples.
    data_train <- data[-c(low:up), ]
    data_test <- data[c(low:up), ]
    
    # Compute componentwise ranks separately in the training and test samples.
    R_train <- apply(data_train, 2, rank)
    R_test <- apply(data_test, 2, rank)
    
    # Evaluate the empirical stable tail dependence function on the
    # training sample. The tail sample size is adjusted to the size of
    # the training portion.
    W_train <- sapply(
      1:q,
      function(m) {
        stdfEmp(
          R_train,
          k = (1 - 1 / num_class) * k,
          grid[m, ]
        )
      }
    )
    
    # Evaluate the empirical stable tail dependence function on the
    # test sample. The tail sample size is adjusted to the size of
    # the test portion.
    W_test <- sapply(
      1:q,
      function(m) {
        stdfEmp(
          R_test,
          k = (1 / num_class) * k,
          grid[m, ]
        )
      }
    )
    
    # Estimate the mixture coefficient and variogram parameter from
    # the training sample using the candidate penalization parameter.
    estim <- minimization(
      start = start,
      w = W_train,
      grid = grid,
      q = q,
      lambda = lambda,
      pen_exp = pen_exp
    )
    
    # Evaluate the fitted parameters on the test sample without adding
    # the penalty to the validation loss.
    CV[class_k] <- loss_function(
      estim[2],
      estim[1],
      W_test,
      grid,
      q,
      lambda = 0,
      pen_exp = pen_exp
    )
  }
  
  # Return the average validation loss across all folds.
  return(mean(CV))
}
#####Part 4 main 
main <- function(
    data,
    grid,
    lambda_grid,
    k,
    start,
    pen_exp,
    cl,
    estim_tree,
    use_threshold 
) {
  # Initialize the estimated forest and extract its edges.
  estim_forest <- estim_tree
  edges <- as_edgelist(estim_tree)
  
  # Estimate the parameters and select lambda for one edge.
  wrap_estim_within_edge <- function(edge , start) {
    marginal_data <- data[, edge, drop = FALSE]
    
    estim_within_edge(
      marginal_data = marginal_data,
      lambda_grid = lambda_grid,
      grid = grid,
      k = k,
      start = start,
      pen_exp = pen_exp,
      cl = cl,
      use_threshold = use_threshold
    )
  }
  
  # Store the full result for each edge.
  edge_results <- lapply(
    seq_len(nrow(edges)),
    function(i) wrap_estim_within_edge(edges[i, ] , start[i , ] )
  )
  
  # Extract the estimated parameters and selected lambda values.
  estim_par <- do.call(
    rbind,
    lapply(edge_results, function(result) result$estimate)
  )
  
  lambda_optim <- vapply(
    edge_results,
    function(result) result$lambda_optim,
    numeric(1)
  )
  
  # Remove edges or refit unpenalized parameters when required.
  for (i in seq_len(nrow(estim_par))) {
    if (estim_par[i, 1] == 0) {
      estim_forest <- delete_edges(
        estim_forest,
        E(estim_forest, P = edges[i, ])
      )
    }
    
    if (estim_par[i, 1] != 0 && estim_par[i, 1] != 1) {
      marginal_data <- data[, edges[i, ], drop = FALSE]
      
      estim_par[i, ] <- param_estim(
        marginal_data,
        grid,
        lambda = 0,
        k = k,
        start = estim_par[i, ],
        pen_exp = pen_exp
      )
    }
  }
  
  # Associate each selected penalization parameter with its edge.
  selected_lambda <- data.frame(
    node_1 = edges[, 1],
    node_2 = edges[, 2],
    lambda_optim = lambda_optim
  )
  
  return(list(
    "estimated tree" = estim_tree,
    "estimated parameters" = estim_par,
    "selected lambda" = selected_lambda,
    "estimated forest" = estim_forest, "edge results" = edge_results
  ))
}
###Part 5: helper_functions_dataanalysis 

#########These are the functions used for choosing k_pair that minimizes the distance between empirical and fitted chi and  computing the bootstrap score 
##### stdf of the HR model -------------------------------------------------------
stdf_HRd <- function(x, Gamma) {
  d <- length(x); result <- 0
  suppx <- which(x > 0)
  if (length(suppx) == 1) return(x[suppx])
  for (j in seq_len(d)) {
    if (x[j] == 0) next
    index <- setdiff(seq_len(d), j)
    eta <- log(x[j] / x[index]) + Gamma[j, index] / 2
    eta[x[index] == 0] <- Inf
    Sigma <- (outer(Gamma[j, index], Gamma[j, index], "+") - Gamma[index, index]) / 2
    probability <- mvtnorm::pmvnorm(lower = rep(-Inf, d - 1), upper = eta, mean = rep(0, d - 1), sigma = Sigma)[1]
    result <- result + x[j] * probability
  }
  result
}



stdf_mix_HRd <- function(x, A, Gamma) {
  result <- 0
  
  for (k in seq_len(ncol(A))) {
    J_k <- which(A[, k] > 0)
    if (length(J_k) == 0) next
    
    x_k <- A[J_k, k] * x[J_k]
    
    if (length(J_k) == 1) {
      result <- result + x_k
    } else {
      result <- result + stdf_HRd(x_k, Gamma[J_k, J_k, drop = FALSE])
    }
  }
  
  result
}



####Extract matrices A and Gamma of a mixture Hussler Reiss model
extract_result <- function(estimation_fitted, tree = NULL, tol = 1e-8) {
  # tree: the (connected) tree passed to main(). Required when some a = 0.
  # Gamma: completed on the full tree, then Gamma_ij = Inf for i, j in different
  # components of the tree without the a = 0 edges (asymptotic independence).
  forest <- estimation_fitted$`estimated forest`
  pairs_A     <- estimation_fitted$`estimated parameters`[, 1]
  pairs_Gamma <- estimation_fitted$`estimated parameters`[, 2]
  if (is.null(tree)) {
    if (igraph::ecount(forest) != length(pairs_A)) stop("Some a = 0: pass the tree used in main() via 'tree ='.")
    tree <- forest
  }
  stopifnot(igraph::ecount(tree) == length(pairs_A), igraph::is_connected(tree))
  igraph::V(tree)$name  <- as.character(seq_len(igraph::vcount(tree)))
  igraph::V(tree)$label <- igraph::V(tree)$name
  
  obj <- coeff_matrix_construction(tree, pairs_A)           # directions crossing a = 0 edges get weight 0
  A <- obj$coeff_matrix
  extreme_directions <- lapply(seq_len(ncol(A)), function(k) which(A[, k] > 0))
  
  Gamma <- complete_Gamma(pairs_Gamma, tree)
  zero_edges <- which(pairs_A <= tol)
  if (length(zero_edges)) {
    memb <- igraph::components(igraph::delete_edges(tree, zero_edges))$membership
    Gamma[outer(memb, memb, "!=")] <- Inf                     # different components: asymptotic independence
  }
  list("A" = A, "Gamma" = Gamma, "extreme_directions" = extreme_directions, "components" = if (length(zero_edges)) memb else rep(1, igraph::vcount(tree)))
}


coeff_matrix_construction <- function(
  tree,
  vec_a,
  only_extr_dir = FALSE
) {
  # Retained for compatibility with the original function interface.
  invisible(only_extr_dir)

  edges <- as.data.frame(
    igraph::get.edgelist(tree)
  )

  a <- list()

  for (k in seq_len(nrow(edges))) {
    i <- edges[k, 1L]
    j <- edges[k, 2L]

    a[[paste0("a_", i, "_", j)]] <- vec_a[k]
  }

  connected_subgraphs <- get_all_connected_subgraphs(tree)

  coeff <- lapply(
    connected_subgraphs,
    function(subtree) {
      coeff_construction(
        edges = edges,
        a = a,
        subtree = subtree
      )
    }
  )

  non_zero <- which(coeff != 0)
  extreme_direction_graphs <- connected_subgraphs[non_zero]
  coeff <- coeff[non_zero]

  num_extreme_directions <- length(extreme_direction_graphs)

  A <- matrix(
    0,
    nrow = length(tree),
    ncol = num_extreme_directions,
    byrow = TRUE
  )

  name_to_row <- setNames(
    seq_len(igraph::vcount(tree)),
    igraph::V(tree)$name
  )

  for (k in seq_len(num_extreme_directions)) {
    vertices_k <- igraph::V(
      extreme_direction_graphs[[k]]
    )$name

    extreme_direction_index <- name_to_row[vertices_k]

    A[extreme_direction_index, k] <- coeff[[k]]
  }

  extreme_directions <- list()

  for (k in seq_along(extreme_direction_graphs)) {
    extreme_directions[[length(extreme_directions) + 1L]] <-
      as.numeric(
        igraph::V(extreme_direction_graphs[[k]])$name
      )
  }

  list(
    coeff_matrix = A,
    extreme_directions = extreme_directions
  )
}

coeff_construction <- function(edges, a, subtree) {
  coeff <- 1

  sub_edges <- as.data.frame(
    igraph::get.edgelist(subtree)
  )

  subtree_vertices <- as.numeric(
    igraph::as_ids(igraph::V(subtree))
  )

  for (k in seq_len(nrow(edges))) {
    i <- edges[k, 1L]
    j <- edges[k, 2L]

    if (i %in% subtree_vertices || j %in% subtree_vertices) {
      row_match <- apply(
        sub_edges,
        1L,
        function(row) all(row == edges[k, ])
      )

      edge_name <- paste0("a_", i, "_", j)

      if (any(row_match)) {
        coeff <- coeff * a[[edge_name]]
      } else {
        coeff <- coeff * (1 - a[[edge_name]])
      }
    }
  }

  coeff
}

get_all_connected_subgraphs <- function(graph) {
  nodes <- as.vector(igraph::V(graph))
  num_nodes <- length(nodes)

  all_subgraph_vertex_sets <- list()

  backtrack <- function(
    current_nodes,
    available_neighbors,
    forbidden_nodes
  ) {
    all_subgraph_vertex_sets[[length(all_subgraph_vertex_sets) + 1L]] <<-
      current_nodes

    for (u in available_neighbors) {
      if (u %in% forbidden_nodes) {
        next
      }

      u_neighbors <- as.vector(igraph::neighbors(graph, u))

      new_neighbors <- setdiff(
        u_neighbors,
        c(current_nodes, forbidden_nodes)
      )

      next_available <- unique(c(
        setdiff(available_neighbors, u),
        new_neighbors
      ))

      backtrack(
        c(current_nodes, u),
        next_available,
        forbidden_nodes
      )

      forbidden_nodes <- c(forbidden_nodes, u)
    }
  }

  forbidden <- c()

  for (i in seq_len(num_nodes)) {
    start_node <- nodes[i]
    init_neighbors <- as.vector(
      igraph::neighbors(graph, start_node)
    )
    init_neighbors <- setdiff(init_neighbors, forbidden)

    backtrack(
      c(start_node),
      init_neighbors,
      forbidden
    )

    forbidden <- c(forbidden, start_node)
  }

  lapply(all_subgraph_vertex_sets, function(vertex_set) {
    igraph::induced_subgraph(
      graph,
      vids = vertex_set
    )
  })
}


extreme_direction_frequencies <- function(bootstrap_results) {
  B <- length(bootstrap_results)
  directions <- lapply(bootstrap_results, function(res) unique(vapply(res$extreme_directions, function(J) paste(sort(J), collapse = ","), character(1))))
  counts <- sort(table(unlist(directions)), decreasing = TRUE)
  data.frame(direction = paste0("{", names(counts), "}"), count = as.integer(counts), frequency = as.integer(counts) / B, row.names = NULL)
}

AGamma2chi <- function(A , Gamma ,d){
  chi_fit <- diag(1, d)
  for (i in seq_len(d - 1L)) {
    for (j in (i + 1L):d) {
      v <- numeric(d); v[c(i, j)] <- 1
      chi_fit[i, j] <- chi_fit[j, i] <- 2 - stdf_mix_HRd(v, A, Gamma)
    }
  }
  return(chi_fit)
}


pairwise_chi_loss <- function(A, Gamma, chi_emp) {
  d <- nrow(A); chi_fit <- diag(1, d)
  
  for (i in seq_len(d - 1L)) {
    for (j in (i + 1L):d) {
      v <- numeric(d); v[c(i, j)] <- 1
      chi_fit[i, j] <- chi_fit[j, i] <- 2 - stdf_mix_HRd(v, A, Gamma)
    }
  }
  
  differences <- chi_emp[upper.tri(chi_emp)] - chi_fit[upper.tri(chi_fit)]
  list(loss = sum(differences^2), chi_fit = chi_fit, differences = differences)
}



Loss <- function(Grid_points, kn, estimation_mixHR, Gamma_HR, test_data) {
  mix_params <- extract_result(estimation_mixHR)
  A <- mix_params$A
  Gamma_mixHR <- mix_params$Gamma
  R <- apply(test_data, 2, rank)
  k <- round(kn * nrow(test_data))
  q <- nrow(Grid_points)
  
  w_emp <- vapply(seq_len(q), function(m) stdfEmp(R, k, Grid_points[m, ]), numeric(1))
  w_mixHR <- vapply(seq_len(q), function(m) stdf_mix_HRd(Grid_points[m, ], A, Gamma_mixHR), numeric(1))
  w_HR <- vapply(seq_len(q), function(m) stdf_HRd(Grid_points[m, ], Gamma_HR), numeric(1))
  
  score_mixHR <- sum((w_emp - w_mixHR)^2)
  score_HR <- sum((w_emp - w_HR)^2)
  
  list(score_mixHR = score_mixHR, score_HR = score_HR, diff_score = score_mixHR - score_HR)
}

starting_point <- function(data, nrcol, quant = 0.9) {
  N <- nrow(data); dataP <- apply(data, 2, function(x) N / (N + 0.5 - rank(x)))
  threshold <- stats::quantile(rowSums(dataP), quant); dataU <- dataP[rowSums(dataP) > threshold, , drop = FALSE]
  angular <- t(apply(dataU, 1, function(x) x / sum(x)))
  if (nrow(angular) < nrcol) stop("Not enough threshold exceedances for the requested number of columns.")
  fit <- stats::kmeans(angular, centers = nrcol, nstart = 5)
  centers <- sapply(seq_len(nrcol), function(j) fit$centers[j, ] * fit$size[j])
  t(apply(centers, 1, function(x) x / sum(x)))
}

#####Transform data to Pareto margins 
fit_margin <- function(z, p_u = 0.95) {
  z <- as.numeric(z); u <- unname(quantile(z, p_u))
  g <- mev::fit.gpd(z, threshold = u)$estimate
  list(z_sorted = sort(z), n = length(z), u = u, p_u = p_u, scale = unname(g["scale"]), shape = unname(g["shape"]))
}

# ---- Transform residuals to the standard Pareto scale ----
to_pareto <- function(z, m) {
  z <- as.numeric(z)
  F <- findInterval(z, m$z_sorted) / (m$n + 1)              # empirical part, never exactly 1
  tail <- z > m$u
  if (any(tail)) {
    y <- (z[tail] - m$u) / m$scale
    surv <- if (abs(m$shape) < 1e-8) exp(-y) else pmax(1 + m$shape * y, 0)^(-1 / m$shape)
    F[tail] <- 1 - (1 - m$p_u) * surv                        # GPD tail
  }
  1 / (1 - F)
}

####Inclusin-exclusion to compute exponent measure 

##### Lambda({x : x_j > q_j for j in J, x_i <= q_i otherwise}), inclusion-exclusion
Lambda_only_J <- function(q, J, Gamma) {
  d <- length(q); Jc <- setdiff(seq_len(d), J); total <- 0
  for (m in 0:length(J)) {
    if (m == 0 && !length(Jc)) next
    S_list <- if (m == 0) list(integer(0)) else lapply(combn(length(J), m, simplify = FALSE), function(s) J[s])
    for (S in S_list) {
      T <- c(Jc, S)
      total <- total + (-1)^(length(S) + 1) * stdf_HRd(1 / q[T], Gamma[T, T, drop = FALSE])
    }
  }
  total
}


plot_estimated_tree <- function(tree, parameters, indices, parameter_col = 1,
                                digits = 2, label_pos = 0.65, circular = FALSE) {
  lab_v <- as.character(indices)
  lab_e <- formatC(parameters[, parameter_col], format = "f", digits = digits)
  
  lay0 <- igraph::layout_as_tree(tree)                     # used to find parent/child
  lay  <- igraph::norm_coords(igraph::layout_as_tree(tree, circular = circular),
                              xmin = -1, xmax = 1, ymin = -1, ymax = 1)
  
  plot(
    tree, layout = lay, rescale = FALSE, xlim = c(-1.1, 1.1), ylim = c(-1.1, 1.1),
    vertex.label = lab_v, vertex.size = 22, vertex.color = "white",
    vertex.frame.color = "black", vertex.label.color = "black", vertex.label.cex = 0.85,
    edge.color = "grey35", edge.width = 1.2, edge.label = NA, edge.curved = FALSE,
    margin = 0.08, asp = 0
  )
  
  # edge labels placed at fraction label_pos from parent to child
  ends <- igraph::ends(tree, igraph::E(tree), names = FALSE)
  par <- ifelse(lay0[ends[, 1], 2] >= lay0[ends[, 2], 2], ends[, 1], ends[, 2])
  chi <- ifelse(par == ends[, 1], ends[, 2], ends[, 1])
  x <- lay[par, 1] + label_pos * (lay[chi, 1] - lay[par, 1])
  y <- lay[par, 2] + label_pos * (lay[chi, 2] - lay[par, 2])
  w <- graphics::strwidth(lab_e, cex = 0.75); h <- graphics::strheight(lab_e, cex = 0.75)
  graphics::rect(x - 0.5 * w, y - 0.5 * h, x + 0.5 * w, y + 0.5 * h, col = "white", border = NA)
  graphics::text(x, y, lab_e, col = "#B2182B", cex = 0.75)
  
  invisible(tree)
}

event_thresholds <- function(date, J_names, Z_train, Z_test) {
  n <- nrow(Z_train)
  J <- match(J_names, indices)
  z_day <- as.numeric(Z_test[date, indices])
  x_day <- sapply(seq_len(d), function(j) 1 / (1 - sum(Z_train[, j] <= z_day[j]) / (n + 1)))
  X_train <- apply(Z_train, 2, function(z) 1 / (1 - rank(z) / (n + 1)))
  q95 <- apply(X_train, 2, quantile, 0.95)
  critical_t <- unname(x_day / q95)
  critical_t[-J] <- 1
  list(date = date, J_names = J_names, J = J, critical_t = critical_t)
}

event_probability <- function(ev, A, Gamma, MST_Gamma, p_any, Lambda_01C_mix, Lambda_01C_HR) {
  J <- ev$J; critical_t <- ev$critical_t
  Lambda_mix <- 0
  for (k in which(colSums(A[J, , drop = FALSE] > 0) == length(J))) {
    JK <- which(A[, k] > 0)
    Lambda_mix <- Lambda_mix + Lambda_only_J(critical_t[JK] / A[JK, k], match(J, JK), Gamma[JK, JK, drop = FALSE])
  }
  Lambda_HR <- Lambda_only_J(critical_t, J, MST_Gamma)
  p_mix <- Lambda_mix / Lambda_01C_mix * p_any
  p_HR  <- Lambda_HR  / Lambda_01C_HR  * p_any
  data.frame(date = ev$date, J = paste(ev$J_names, collapse = "+"),
             level_J = paste(round(critical_t[J], 2), collapse = ", "),
             p_mix = p_mix, p_HR = p_HR,
             return_years_mix = 1 / (252 * p_mix), return_years_HR = 1 / (252 * p_HR))
}


stdfEmp <- function(ranks, k, cst = rep(1, ncol(ranks))) {
  n <- nrow(ranks)
  k <- as.integer(k)                                       # as in tailDepFun: k is truncated to an integer
  thr <- matrix(n + 0.5 - k * cst, nrow = n, ncol = ncol(ranks), byrow = TRUE)
  sum(rowSums(ranks >= thr) > 0) / k
}
