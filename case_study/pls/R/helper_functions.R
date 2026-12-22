# ============================================================
# Helper functions: utilities, cross-validation weights, starting values,
# evaluation of extreme directions, and data generators for simulations.
# Requires the packages tailDepFun (stdfEmp), mev (rmev, for simulations),
# gtools (permutations, for shuffleCols), and copula + matrixcalc (Noise_simulator).
# ============================================================

construct_symmetric_matrix_2 <- function(vec) {
  # Determine d from the length of vec
  d <- (1 + sqrt(1 + 8 * length(vec))) / 2
  if (d != floor(d)) stop("Vector length is incorrect for a symmetric matrix")
  d <- as.integer(d)

  # Initialize d x d matrix with 1s on the diagonal
  mat <- diag(  0, d, d)

  # Fill the upper triangle row by row
  index <- 1
  for (i in 1:(d-1)) {
    for (j in (i+1):d) {
      mat[i, j] <- vec[index]
      index <- index + 1
    }
  }

  # Make the matrix symmetric
  mat[lower.tri(mat)] <- t(mat)[lower.tri(mat)]

  return(mat)
}

# Cholesky parametrization of a variogram matrix (used with gamma_param = "cholesky").
# A symmetric d x d matrix Gamma with zero diagonal is a valid variogram matrix iff
# Sigma^(1) = (Gamma_1s + Gamma_1t - Gamma_st)/2, s,t = 2..d, is positive definite.
# theta holds the lower triangle (column by column) of the Cholesky factor L of Sigma^(1),
# with the log of its diagonal; the variogram vector is the upper triangle of Gamma, row by row.
gamma_vector_from_chol_par <- function(theta, d) {
  m <- d - 1L
  L <- matrix(0, m, m)
  L[lower.tri(L, diag = TRUE)] <- theta
  diag(L) <- exp(diag(L))
  S <- tcrossprod(L)
  G <- matrix(0, d, d)
  G[1, -1] <- G[-1, 1] <- diag(S)
  G[-1, -1] <- outer(diag(S), diag(S), "+") - 2 * S
  t(G)[lower.tri(G)]
}

chol_par_from_gamma_vector <- function(gamma_vector, d, min_eigen = 1e-6) {
  G <- construct_symmetric_matrix_2(gamma_vector)
  S <- (outer(G[1, -1], G[1, -1], "+") - G[-1, -1, drop = FALSE]) / 2
  e <- eigen(S, symmetric = TRUE)
  if (min(e$values) < min_eigen) S <- e$vectors %*% diag(pmax(e$values, min_eigen), nrow = length(e$values)) %*% t(e$vectors)  # nearest positive definite
  L <- t(chol(S))
  diag(L) <- log(diag(L))
  L[lower.tri(L, diag = TRUE)]
}

# Empirical variogram (Engelke and Hitz, 2020): for each variable m, the variance of
# log Y_s - log Y_t over the observations with Y_m above its p-quantile, on the unit-Pareto
# scale, averaged over m. Each term, and hence the average, is a valid variogram matrix.
empirical_variogram <- function(X, p = 0.985) {
  n <- nrow(X); d <- ncol(X)
  Y <- apply(X, 2, function(x) 1 / (1 - rank(x) / (n + 1)))
  G <- matrix(0, d, d)
  for (m in seq_len(d)) {
    L <- log(Y[Y[, m] > stats::quantile(Y[, m], p), , drop = FALSE])
    C <- stats::cov(L)
    G <- G + outer(diag(C), diag(C), "+") - 2 * C
  }
  G <- G / d
  dimnames(G) <- list(colnames(X), colnames(X))
  G
}

normalize_group <- function(v, group_size) {
  if (length(v) %% group_size != 0L) stop("length(v) must be divisible by group_size.")
  out <- v
  for (i in seq(1L, length(v), by = group_size)) {
    index <- i:(i + group_size - 1L); total <- sum(v[index])
    if (total > 0) out[index] <- v[index] / total
  }
  out
}

# Cross-validation weights: empirical stdf on each training fold and test fold.
# Fold sizes and thresholds as in the original code: (1 - 1/num_class) * k on the
# training part and k / num_class on the test part (stdfEmp truncates k to an integer).
# The fold boundaries coincide with the original ones when N is divisible by num_class.
W_calculus <- function(k, num_class, X, grid, q = nrow(grid)) {
  N <- nrow(X)
  bounds <- round(seq(0, N, length.out = num_class + 1L))
  W_train <- vector("list", num_class)
  W_test <- vector("list", num_class)
  for (class_k in seq_len(num_class)) {
    test_index <- (bounds[class_k] + 1L):bounds[class_k + 1L]
    R_train <- apply(X[-test_index, , drop = FALSE], 2, rank)
    R_test <- apply(X[test_index, , drop = FALSE], 2, rank)
    W_train[[class_k]] <- sapply(seq_len(q), function(m) stdfEmp(R_train, k = (1 - 1 / num_class) * k, grid[m, ]))
    W_test[[class_k]] <- sapply(seq_len(q), function(m) stdfEmp(R_test, k = (1 / num_class) * k, grid[m, ]))
  }
  list(train = W_train, test = W_test)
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

extract_signatures <- function(A) {
  if (!is.matrix(A)) stop("A must be a matrix.")
  unique(lapply(seq_len(ncol(A)), function(k) which(A[, k] > 0)))
}

EDS <- function(L1, L2) {
  s1 <- vapply(L1, function(x) paste(sort(x), collapse = ","), character(1))
  s2 <- vapply(L2, function(x) paste(sort(x), collapse = ","), character(1))
  union_set <- union(s1, s2); if (!length(union_set)) return(0)
  1 - length(intersect(s1, s2)) / length(union_set)
}

simulate_sparse_A <- function(d, r, sparse_proportion, support = NULL,
                              min_nonzero_per_row = 2L,
                              require_nonzero_columns = TRUE,
                              max_attempts = 10000L, min_A = 0.2) {
  if (d < 1L || r < 1L) stop("d and r must be positive.")
  if (sparse_proportion < 0 || sparse_proportion >= 1) stop("sparse_proportion must be in [0,1).")
  if (min_A <= 0 || min_A >= 1) stop("min_A must be in (0,1).")

  is_valid <- function(S) {
    signatures <- apply(S, 2, paste0, collapse = "")
    all(rowSums(S) >= min_nonzero_per_row) &&
      (!require_nonzero_columns || all(colSums(S) > 0L)) &&
      length(unique(signatures)) == r &&
      all(rowSums(S) * min_A <= 1)
  }

  if (!is.null(support)) {
    if (!is.matrix(support) || !all(dim(support) == c(d, r))) stop("support must be a d x r matrix.")
    if (!all(support %in% c(0, 1))) stop("support must contain only 0 and 1.")

    support_matrix <- matrix(as.integer(support), d, r)
    if (!is_valid(support_matrix)) stop("The specified support does not satisfy the constraints.")
  } else {
    total_entries <- d * r
    target_nonzero <- total_entries - round(sparse_proportion * total_entries)
    minimum_nonzero <- max(d * min_nonzero_per_row, if (require_nonzero_columns) r else 0L)

    if (target_nonzero < minimum_nonzero) stop("The requested sparsity is incompatible with the constraints.")

    support_matrix <- NULL

    for (attempt in seq_len(max_attempts)) {
      candidate <- matrix(0L, d, r)
      candidate[sample.int(total_entries, target_nonzero)] <- 1L

      if (is_valid(candidate)) {
        support_matrix <- candidate
        break
      }
    }

    if (is.null(support_matrix)) stop("No valid support found.")
  }

  A <- matrix(0, d, r)

  for (i in seq_len(d)) {
    active <- which(support_matrix[i, ] == 1L)
    m <- length(active)
    remaining <- 1 - m * min_A
    weights <- rexp(m)

    A[i, active] <- min_A + remaining * weights / sum(weights)
  }

  A
}

simulate_sparse_A_pairs <- function(d = 3L, r = 3L, min_value = 0.1, max_value = 0.9) {
  if (d != 3L || r != 3L) stop("This function requires d = r = 3.")
  if (min_value <= 0 || max_value <= min_value) stop("Invalid value range.")

  # Column signatures: {1,2}, {1,3}, {2,3}
  support <- matrix(c(
    1, 1, 0,
    1, 0, 1,
    0, 1, 1
  ), nrow = 3, byrow = TRUE)

  A <- matrix(0, nrow = d, ncol = r)
  A[support == 1L] <- runif(sum(support), min = min_value, max = max_value)

  # Normalize each row to sum to one
  A <- A / rowSums(A)

  return(A)
}


empirical_cdf <- function(x) rank(x, ties.method = "max") / length(x)

fun_estimate_empirical_corr <- function(X, q) {
  d <- ncol(X); N <- nrow(X); U <- apply(X, 2, empirical_cdf); chi <- matrix(0, d, d)
  for (s in seq_len(d)) for (t in seq_len(d)) chi[s, t] <- min(1, mean(U[, s] > q & U[, t] > q) / (1 - q))
  chi[upper.tri(chi)]
}



N_generate_Mix_log <- function(N, A, alpha) {
  r <- ncol(A)
  if(length(alpha) == 1){alpha <- rep(alpha,r)}
  Z <- vector('list', length = r)
  for(k  in 1:r){
    Z[[k]] <- matrix(0,nrow(A),N)
    sig <- which(A[,k]>0)
    Z[[k]][sig,] <- t(rmev(N, length(sig), param = 1/alpha[k], model = "log"))*A[sig,k]
  }
  M <- apply(simplify2array(Z),c(1,2),max)
  return(t(M))
}



# ? = sqrt(G)/2.
# The relationship between ? and r�the dependence parameter of the H�sler�Reiss (HR) model�
# in the R package `evd` is discussed in the documentation of the `rmev` function.
# Express r in terms of G using the stdf expression
# provided in Section 4.2.2 of https://link.springer.com/article/10.1007/s10687-024-00501-4
# and the details given on page 14 of http://cran.fhcrc.org/web/packages/evd/evd.pdf.
N_generate_Mix_hr <- function(N, A, Gamma) {
  sigma <- Gamma /4
  r <- ncol(A)
  Z <- vector('list', length = r)
  for(k  in 1:r){
    Z[[k]] <- matrix(0,nrow(A),N)
    sig <- which(A[,k]>0)
    lsig <- length(sig)
    if(lsig == 1){ Z[[k]][sig , ] <- -1/ log( runif(N , 0 , 1) ) * A[sig,k]  }
    else{
      sub_sigma <- sigma[sig , sig]
      Z[[k]][sig,] <- t(rmev(N, lsig, sigma = sub_sigma, model = "hr"))*A[sig,k]
    }
  }
  M <- apply(simplify2array(Z),c(1,2),max)
  return(t(M))
}


Noise_simulator <- function( N , d , shape) {
  bool = FALSE
  while(bool == FALSE) {
    df = (d^2 - d)/2
    Theta = runif(df , 0 , 0.1)
    R = p2P(Theta)
    if(is.positive.definite(R)) {
      bool = TRUE
    }
  }
  Theta = P2p(R)
  #print(Theta)
  myCop <- normalCopula(param = Theta, dim = d, dispstr = "un")
  myMvd <- mvdc(
    copula = myCop,
    margins = rep("unif", d),
    paramMargins = replicate(d, list(min = 0, max = 1), simplify = FALSE)
  )
  U <- rMvdc(N, myMvd)
  frechet_quantile <- function(u) {
    (-log(u))^(-1 / shape)
  }

  X <- apply(U , c(1 , 2) , frechet_quantile)
  return(X)
}

Noise_simulator_ind <- function(N, d, shape) {

  # Independent uniforms
  U <- matrix(runif(N * d), nrow = N, ncol = d)

  # Frechet quantile transformation
  X <- (-log(U))^(-1 / shape)

  return(X)
}


shuffleCols <- function(start, A){
  r <- ncol(A)
  k <- ncol(start)
  perms <- permutations(n = k, r = r)
  temp <- apply(perms, 1, function(j) sum(abs(start[,j] - A)))
  indx <- which(temp == min(temp))
  firstcols <- perms[indx,]
  lastcols <- setdiff(c(1:k),firstcols)
  return(start[,c(firstcols,lastcols)])
}

