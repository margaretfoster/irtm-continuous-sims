## old:
#mse_theta <- function(theta_hat, theta_true) {
#  validate_theta_dims(theta_hat, theta_true)
#  mean((theta_hat - theta_true)^2)
#}

#mse_lambda <- function(lambda_samps, lambda_true) {
#  lambda_hat <- apply(lambda_samps, c(1,2), mean)
#  mean((lambda_hat - lambda_true)^2)
#}

mse <- function(draws, true_vals, use_mean = TRUE) {
  point_est <- apply(draws, c(1, 2), mean)
  squared_errors <- (point_est - true_vals)^2
  
  if (use_mean) {
    return(mean(squared_errors, na.rm = TRUE))
  } else {
    return(squared_errors)
  }
}