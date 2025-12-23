## function to check whether
## thetas are correctly aligned
## and if not, point to why

validate_theta_dims <- function(theta_hat, theta_true) {
  if (nrow(theta_hat) != nrow(theta_true)) {
    stop(sprintf(
      "Theta alignment mismatch: theta_hat has %d rows, theta_true has %d rows",
      nrow(theta_hat), nrow(theta_true)
    ))
  }
}