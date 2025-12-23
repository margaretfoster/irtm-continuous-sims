# diagnostics.R
# MCMC convergence diagnostics for IRT-M simulations

library(coda)

## ============================================================================
## Geweke Diagnostic (convergence test)
## ============================================================================

# Check if Geweke diagnostic fails (p < 0.05 indicates non-convergence)
gew_stat <- function(j) {
  z <- geweke.diag(j)$z
  p_value <- 2 * pnorm(-abs(z))  # Two-sided p-value
  p_value < 0.05                 # TRUE = failed convergence
}

# Return proportion of parameters failing Geweke test
# @param res: N x d x nsamp array of MCMC draws
geweke_fcn <- function(res) {
  mean(apply(res, c(1, 2), gew_stat), na.rm = TRUE)
}

## ============================================================================
## Effective Sample Size
## ============================================================================

# Compute ESS for a single parameter chain
ess_stat <- function(j) {
  effectiveSize(j)
}

# Return mean ESS across all parameters
# @param res: N x d x nsamp array of MCMC draws
ess_fcn <- function(res) {
  mean(apply(res, c(1, 2), ess_stat), na.rm = TRUE)
}

## ============================================================================
## R-hat (Gelman-Rubin) - requires multiple chains
## ============================================================================

# Compute R-hat for a single parameter
# Note: Requires res to be a list of chains
rhat_stat <- function(chain_list) {
  if (length(chain_list) < 2) {
    return(NA)  # Need at least 2 chains
  }
  gelman.diag(as.mcmc.list(lapply(chain_list, mcmc)))$psrf[1, 1]
}

# Return mean R-hat across all parameters
# @param res: list of arrays (one per chain), each N x d x nsamp
# Note: Only works if you have multiple chains
rhat_fcn <- function(res_list) {
  if (length(res_list) < 2) {
    return(NA)
  }
  
  N <- dim(res_list[[1]])[1]
  d <- dim(res_list[[1]])[2]
  
  rhats <- numeric(N * d)
  idx <- 1
  
  for (i in 1:N) {
    for (j in 1:d) {
      chains <- lapply(res_list, function(r) r[i, j, ])
      rhats[idx] <- rhat_stat(chains)
      idx <- idx + 1
    }
  }
  
  mean(rhats, na.rm = TRUE)
}

## ============================================================================
## Lambda Correlation
## ============================================================================

# Compute correlation between estimated and true lambda
# @param lambda_samps: K x d x nsamp array
# @param lambda_true: K x d matrix
lambda_corr <- function(lambda_samps, lambda_true) {
  lambda_hat <- apply(lambda_samps, c(1, 2), mean)
  cor(c(lambda_hat), c(lambda_true), use = "complete.obs")
}

## ============================================================================
## Coverage (Credible Interval)
## ============================================================================

# Compute 95% credible interval coverage
# @param draws: N x d x nsamp array
# @param true_vals: N x d matrix
coverage <- function(draws, true_vals) {
  N <- dim(draws)[1]
  d <- dim(draws)[2]
  
  in_interval <- matrix(NA, N, d)
  
  for (i in 1:N) {
    for (j in 1:d) {
      chain <- draws[i, j, ]
      ci <- quantile(chain, probs = c(0.025, 0.975), na.rm = TRUE)
      in_interval[i, j] <- (true_vals[i, j] >= ci[1]) && (true_vals[i, j] <= ci[2])
    }
  }
  
  mean(in_interval, na.rm = TRUE)
}

## ============================================================================
## MSE (Mean Squared Error)
## ============================================================================

# Compute MSE between posterior mean and true values
# @param draws: N x d x nsamp array
# @param true_vals: N x d matrix
# @p
