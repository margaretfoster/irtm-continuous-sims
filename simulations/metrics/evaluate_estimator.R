## Helper -- has MCMC chain
has_mcmc_chain <- function(fit) {
  "theta_mcmc" %in% names(fit) &&
    inherits(fit$theta_mcmc, "mcmc.list")
}

evaluate_estimator <- function(fit, data, method_name) {
  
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
  
  # Theta MSE
  theta_mse <- mse(theta_draws, data$true_theta)
  lambda_mse <- mse(lambda_draws, data$true_lambda)
  
  # Coverage
  theta_coverage <- tryCatch(
    coverage(theta_draws, data$true_theta),
    error = function(e) {
      cat("ERROR in theta coverage:\n")
      print(e)
      NA
    }
  )
  
  lambda_coverage <- tryCatch(
    coverage(lambda_draws, data$true_lambda),
    error = function(e) {
      cat("ERROR in lambda coverage:\n")
      print(e)
      NA
    }
  )
  
  # Convergence diagnostics
  theta_gew <- tryCatch(
    geweke_fcn(theta_draws),
    error = function(e) {
      cat("ERROR in Geweke:\n")
      print(e)
      NA
    }
  )
  
  theta_ess <- tryCatch(
    ess_fcn(theta_draws),
    error = function(e) {
      cat("ERROR in ESS:\n")
      print(e)
      NA
    }
  )
  
  # Lambda correlation
  lambda_corr_val <- tryCatch(
    lambda_corr(lambda_draws, data$true_lambda),
    error = function(e) {
      cat("ERROR in lambda correlation:\n")
      print(e)
      NA
    }
  )
  
  cat("Metrics computed successfully!\n")
  
  list(
    theta_mse = theta_mse,
    lambda_mse = lambda_mse,
    theta_coverage = theta_coverage,
    lambda_coverage = lambda_coverage,
    theta_gew = theta_gew,
    theta_ess = theta_ess,
    theta_rhat = NA,
    lambda_corr = lambda_corr_val
  )
}

evaluate_estimator_old <- function(fit, data, constraints) {
  
  #----- basic objects ----#
  theta_samps <- fit$theta                # [n_total, d, draws]
  theta_true  <- data$true_theta          # [N, d]
  n_true      <- nrow(theta_true)
  row_is_fake <- constraints$row_is_fake
  
  #----- Trim sampler output for models with fake rows ----#
  if (length(row_is_fake) == dim(theta_samps)[1]) {
    
    # 1. Remove the fake rows
    theta_samps <- theta_samps[!row_is_fake, , , drop = FALSE]
    
    # 2. Now keep only the first N real rows (align by position, never by mask)
    theta_samps <- theta_samps[seq_len(n_true), , , drop = FALSE]
  }
  
  # Now both theta_samps and theta_true correspond to the same N real individuals
  theta_true_use <- theta_true
  
  #----- posterior means ----#
  theta_means <- apply(theta_samps, c(1, 2), mean)  # [N, d]
  
  #----- Rhat / ESS ----#
  if (has_mcmc_chain(fit)) {
    rhat_val <- theta_rhat(fit)
    ess_val  <- theta_ess(fit)
  } else {
    rhat_val <- NA_real_
    ess_val  <- NA_real_
  }
  
  #----- Metrics ----#
  tryCatch({
    list(
      theta_mse   = mse_theta(theta_means, theta_true_use),
      lambda_mse  = mse_lambda(fit$lambda, data$true_lambda),
      theta_cov   = coverage_theta(theta_samps, theta_true_use),
      lambda_cov  = coverage_lambda(fit$lambda, data$true_lambda),
      rhat        = rhat_val,
      ess         = ess_val,
      lambda_corr = lambda_corr(fit$lambda, data$true_lambda)
    )
  }, error = function(e) {
    stop(sprintf("Evaluator failure: %s", e$message))
  })
}
