coverage_theta <- function(theta_samps,
                           theta_true,
                           level = 0.95) {
  # theta_samps: [N, d, draws]
  # theta_true : [N, d]
  
  ## temp debug:
  message("coverage_theta dims: ",
          paste(dim(theta_samps), collapse="x"),
          " vs true: ",
          paste(dim(theta_true), collapse="x"))
  
  lo <- apply(theta_samps, c(1,2),
              quantile, probs = (1 - level) / 2)
  hi <- apply(theta_samps, c(1,2),
              quantile, probs = (1 + level) / 2)
  
  validate_theta_dims(lo, theta_true)
  
  mean(theta_true >= lo & theta_true <= hi)
}



coverage_lambda <- function(lambda_samps, 
                            lambda_true, 
                            level = 0.95) {
  
  lo <- apply(lambda_samps, c(1,2), quantile, probs = (1-level)/2)
  hi <- apply(lambda_samps, c(1,2), quantile, probs = 1 - (1-level)/2)
  mean(lambda_true >= lo & lambda_true <= hi)
  
}


coverage_lambda <- function(lambda_samps, 
                            lambda_true, 
                            level = 0.95) {
  
  lo <- apply(lambda_samps, c(1,2), quantile, probs = (1-level)/2)
  hi <- apply(lambda_samps, c(1,2), quantile, probs = 1 - (1-level)/2)
  mean(lambda_true >= lo & lambda_true <= hi)
  
}
