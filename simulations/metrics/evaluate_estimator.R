## Helper -- has MCMC chain
has_mcmc_chain <- function(fit) {
  "theta_mcmc" %in% names(fit) &&
    inherits(fit$theta_mcmc, "mcmc.list")
}

evaluate_estimator <- function(fit, data, method_name, constraints = NULL) {
  
  # === DIMENSION DIAGNOSTICS ===
  cat("\n=== Dimension Check for method:", method_name, "===\n")
  
  cat("fit$theta dimensions:", dim(fit$theta), "\n")
  cat("data$true_theta dimensions:", dim(data$true_theta), "\n")
  
  cat("fit$lambda dimensions:", dim(fit$lambda), "\n")
  cat("data$true_lambda dimensions:", dim(data$true_lambda), "\n")
  
  # Extract draws
  theta_draws <- fit$theta
  lambda_draws <- fit$lambda
  
  # Check theta dimensions
  if (is.null(dim(theta_draws)) || length(dim(theta_draws)) != 3) {
    stop("theta_draws must be a 3D array (N x d x nsamp)")
  }
  
  # Strip fake anchor rows for models that use them
  if (!is.null(constraints) && !is.null(constraints$row_is_fake)) {
    cat("Stripping", sum(constraints$row_is_fake), "fake anchor rows via align_theta()\n")
    theta_draws <- align_theta(theta_draws, constraints$row_is_fake)
  }
  
  N_fit <- dim(theta_draws)[1]
  d_fit <- dim(theta_draws)[2]
  nsamp <- dim(theta_draws)[3]
  
  N_true <- nrow(data$true_theta)
  d_true <- ncol(data$true_theta)
  
  cat("Extracted: N_fit=", N_fit, ", d_fit=", d_fit, ", nsamp=", nsamp, "\n")
  cat("Expected: N_true=", N_true, ", d_true=", d_true, "\n")
  
  if (N_fit != N_true) {
    stop(sprintf(
      "N mismatch: fit has %d respondents, data has %d",
      N_fit, N_true
    ))
  }
  
  if (d_fit != d_true) {
    stop(sprintf(
      "d mismatch: fit has %d dimensions, data has %d",
      d_fit, d_true
    ))
  }
  
  # Check lambda dimensions
  K_fit <- dim(lambda_draws)[1]
  d_lambda_fit <- dim(lambda_draws)[2]
  
  K_true <- nrow(data$true_lambda)
  d_lambda_true <- ncol(data$true_lambda)
  
  cat("Lambda: K_fit=", K_fit, ", d_lambda_fit=", d_lambda_fit, "\n")
  cat("Lambda: K_true=", K_true, ", d_lambda_true=", d_lambda_true, "\n")
  
  if (K_fit != K_true || d_lambda_fit != d_lambda_true) {
    stop(sprintf(
      "Lambda dimension mismatch: fit is %dx%d, true is %dx%d",
      K_fit, d_lambda_fit, K_true, d_lambda_true
    ))
  }
  
  # === COMPUTE METRICS ===
  cat("Computing metrics...\n")
  
  theta_mse <- mse(theta_draws, data$true_theta)
  lambda_mse <- mse(lambda_draws, data$true_lambda)
  
  theta_coverage <- tryCatch(
    coverage(theta_draws, data$true_theta),
    error = function(e) { cat("ERROR in theta coverage:\n"); print(e); NA }
  )
  
  lambda_coverage <- tryCatch(
    coverage(lambda_draws, data$true_lambda),
    error = function(e) { cat("ERROR in lambda coverage:\n"); print(e); NA }
  )
  
  theta_gew <- tryCatch(
    geweke_fcn(theta_draws),
    error = function(e) { cat("ERROR in Geweke:\n"); print(e); NA }
  )
  
  theta_ess <- tryCatch(
    ess_fcn(theta_draws),
    error = function(e) { cat("ERROR in ESS:\n"); print(e); NA }
  )
  
  lambda_corr_val <- tryCatch(
    lambda_corr(lambda_draws, data$true_lambda),
    error = function(e) { cat("ERROR in lambda correlation:\n"); print(e); NA }
  )
  
  cat("Metrics computed successfully!\n")
  
  list(
    theta_mse      = theta_mse,
    lambda_mse     = lambda_mse,
    theta_coverage = theta_coverage,
    lambda_coverage = lambda_coverage,
    theta_gew      = theta_gew,
    theta_ess      = theta_ess,
    theta_rhat     = NA,
    lambda_corr    = lambda_corr_val
  )
}
