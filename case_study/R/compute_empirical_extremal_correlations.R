#######This is the function to compute empirical extremal correlation between two stations. X is an (n x 2) matrix of observations 

empirical_chi_matrix <- function(data, q) {
  data <- as.matrix(data); data <- data[complete.cases(data), , drop = FALSE]
  n <- nrow(data); d <- ncol(data)
  thresholds <- apply(data, 2, quantile, probs = q, names = FALSE)
  exceedances <- sweep(data, 2, thresholds, ">")
  chi_emp <- crossprod(exceedances) / (n * (1 - q))
  diag(chi_emp) <- 1
  chi_emp
}

