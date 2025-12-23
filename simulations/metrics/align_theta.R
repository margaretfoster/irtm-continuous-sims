## Trims fake from "observed" theta
## in models with anchors
## uses the row_is_fake index built into the generate_constraints() function

align_theta <- function(theta_samps, row_is_fake) {
  
  if (length(dim(theta_samps)) == 3L) {
    theta_hat <- apply(theta_samps, c(1,2), mean)
  } else {
    theta_hat <- theta_samps
  }
  
  theta_hat[!row_is_fake, , drop = FALSE]
}