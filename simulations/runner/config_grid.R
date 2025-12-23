load_sim_config <- function() {
  
  ## parameter grid for data
  param_grid <- expand.grid(
    N = c(50, 100, 500, 1000),
    K = c(5, 10, 20),
    d = c(2, 5),
    dist_type = c("normal", "skewed", "heavy_t"),
    ## All possible distributions:
    #dist_type = c("normal", "skewed", "heavy_t",
    #"mixture", "bounded", "log_normal","power_law"),
    sim = seq_len(10), #10 reps of each config
    stringsAsFactors = FALSE
  )
  
  ## control settings
  control <- list(
    nburn = 1000,
    nsamp = 2000,
    thin  = 1,
    lambda_zero_pct = 0,
    methods = c("oracle", "unconstrained", "irtm_wrapper"),
    ## no benchmark to see if the problem rests there or
    ## is also in the rest
    #methods = c("unconstrained", "irtM", "irtM_wrapper"),
    nchains = 1,
    seed = 1202
  )
  
  list(
    param_grid = param_grid,
    control = control
  )
}
