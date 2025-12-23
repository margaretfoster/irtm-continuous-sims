## small dev config
## to test if changes run
load_sim_config <- function() {
  
  param_grid <- expand.grid(
    N = c(50, 100, 500, 1000),
    K = c(5, 10, 20),
    d = c(2, 3, 5),
    dist_pattern = c(
      # Homogeneous- single distribution
      "normal", "skewed", "heavy_t", "mixture", 
      "bounded",
      "log_normal", #log-normal and power law break sampler
      "power_law", # but go in as limits of  
      # Heterogeneous- mixed distributions:
      "hetero_balanced", #uses "normal", "heavy_t", "skewed", "bounded", "mixture"
      "hetero_moderate"  #uses: "normal", "skewed", "mixture"
    ),
    sim = seq_len(10),
    stringsAsFactors = FALSE
  )
  
  control <- list(
    nburn = 10^3,
    nsamp = 5*10^3,
    thin  = 1,
    lambda_zero_pct = 0,
    methods = c("irtm_wrapper",  "unconstrained"),
    nchains = 1,
    seed = 1207
  )
  
  list(param_grid = param_grid, 
       control = control)
}
