generate_dataset <- function(N, #number of units (rows)
                             K, #number of items (columns)
                             d, #dimensions to find
                             ## can be either string (single type of dist)
                             ## or vector of distributions,
                             # max length K (number of columns)
                             dist_type, #string or vector
                             lambda_zero_pct = 0, #sparsity, if needed
                             seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  
  # Handle dist_type as scalar or vector
  if (length(dist_type) == 1) {
    dist_vec <- rep(dist_type, K) #same dist type for all vectors
  } else if (length(dist_type) == K) {
    dist_vec <- dist_type
  } else {
    stop("dist_type must be either length 1 (homogeneous) or length K (heterogeneous)")
  }
  
  # latent covariance
  Sigma_raw <- matrix(runif(d*d, -1, 1), d, d)
  Sigma_raw[lower.tri(Sigma_raw)] <- t(Sigma_raw)[lower.tri(Sigma_raw)]
  true_Sigma <- cov2cor(Sigma_raw %*% Sigma_raw) #helper from statsmodels
  
  # latent traits
  true_theta  <- mvtnorm::rmvnorm(N, rep(0, d), true_Sigma)
  true_lambda <- mvtnorm::rmvnorm(K, rep(0, d), diag(d))
  true_b      <- rnorm(K, 0, 1)
  
  # sparsity in lambda
  num_zero <- floor(lambda_zero_pct * K * d)
  if (num_zero > 0) {
    idx <- sample(seq_len(K*d), num_zero, replace = FALSE)
    true_lambda[idx] <- 0
  }
  
  # M matrix (direction constraints)
  # (MJF- note that M matrix generated from true lambda
  # so all runs are oracle.)
  M <- array(NA_real_, c(d, d, K))
  for (k in 1:K) M[,,k] <- diag(d) * sign(true_lambda[k,])
  
  # observed Y with heterogeneous distributions
  Y <- matrix(NA_real_, N, K)
  for (i in 1:N) {
    for (j in 1:K) {
      mu_ij <- sum(true_lambda[j,] * true_theta[i,]) - true_b[j]
      Y[i,j] <- generate_Y(mu_ij, dist_vec[j])  # Use item-specific distribution
    }
  }
  
  # Explicit character column names to satisfy irt_m() wrapper
  colnames(Y) <- paste0("item", seq_len(ncol(Y)))
  
  list(
    Y = Y,
    true_theta = true_theta,
    true_lambda = true_lambda,
    true_b = true_b,
    true_Sigma = true_Sigma,
    M = M,
    dist_vec = dist_vec  # Return the actual distribution vector used
  )
}
