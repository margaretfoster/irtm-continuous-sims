## --------------------------------------------------------------------
## generate_Y.R
## Generate observed Y given latent mean mu and distribution type.
## This is used by generate_dataset() to simulate item responses.
## --------------------------------------------------------------------

generate_Y <- function(mu, dist_type) {
  
  switch(
    dist_type,
    
    # Gaussian noise
    "normal" = {
      mu + rnorm(1, 0, 1)
    },
    
    # Heavy-tailed t noise
    "heavy_t" = {
      mu + rt(1, df = 3)
    },
    
    # Skew-normal noise
    "skewed" = {
      sn::rsn(1, xi = mu, omega = 1, alpha = 5)
    },
    
    # Truncated normal noise
    "bounded" = {
      val <- mu + rnorm(1, 0, 1)
      pmax(pmin(val, 3), -3)
    },
    
    # Two-component Gaussian mixture
    "mixture" = {
      if (runif(1) < 0.9) {
        mu + rnorm(1, 0, 1)
      } else {
        mu + rnorm(1, 0, 5)
      }
    },
    
    # Pareto-type heavy tail
    "power_law" = {
      xm <- 1
      alpha <- 2.5
      x <- xm * (runif(1))^(-1/alpha)
      mu + x
    },
    
    # Log-normal noise
    "log_normal" = {
      sigma <- 1.5
      x <- rlnorm(1, meanlog = 0, sdlog = sigma)
      mu + x
    },
    
    # Default: unknown dist type
    stop("Unknown distribution type: ", dist_type)
  )
}
