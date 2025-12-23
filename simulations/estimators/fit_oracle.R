# Fit benchmark using irt_m() wrapper
## takes true lambda and sets the Y_fake

fit_oracle <- function(data, d, nburn, nsamp, thin, progress = FALSE) {
  
  # Build M_df from TRUE lambda signs (oracle knowledge)
  M_df <- data.frame(item = colnames(data$Y), stringsAsFactors = FALSE)
  
  for (j in 1:d) {
    M_df[[paste0("dim", j)]] <- sign(data$true_lambda[, j])
  }
  
  # Use package function with perfect M-matrix
  irt_m(
    Y_in = data$Y,
    d = d,
    M_matrix = M_df,
    family = "continuous",
    nburn = nburn,
    nsamp = nsamp,
    thin = thin,
    learn_loadings = FALSE
  )
}