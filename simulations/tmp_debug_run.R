## Temp debug run-- small sampler
## to catch where there are mismatched thetas
## looking for coverage of all of the models

source("sim_init.R")

param   <- config$param_grid[1, ]
control <- config$control

sim_data <- generate_dataset(
  N = param$N,
  K = param$K,
  d = param$d,
  dist_type = param$dist_type,
  lambda_zero_pct = control$lambda_zero_pct,
  seed = control$seed + param$sim
)

fit_wrap <- fit_irtM_wrapper(sim_data,
                             d = param$d,
                             nburn = 10,
                             nsamp = 10, 
                             thin = 1)

str(fit_wrap)
