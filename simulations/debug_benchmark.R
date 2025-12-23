source("sim_init.R")

param   <- config$param_grid[1, ]
control <- config$control

tmp_control <- config$control
tmp_control$methods <- "benchmark"

run_one_sim_tmp <- function(param, control) {
  
  data <- generate_dataset(
    N = param$N,
    K = param$K,
    d = param$d,
    dist_type = param$dist_type,
    lambda_zero_pct = control$lambda_zero_pct,
    seed = control$seed + param$sim
  )
  print("dims of data true_theta")
  print(dim(data$true_theta))
  
  constraints <- build_constraints(data, d = param$d)
  
  out <- list()
  out <- list()
  
  for (method in control$methods) {
    
    fit_fun <- get(paste0("fit_", method))
    
    if (method == "benchmark") {
      fit <- fit_fun(data, constraints, param$d,
                     control$nburn, control$nsamp, control$thin)
      out[[method]] <- fit
      next
    }
  }
  out
}

res <- run_one_sim_tmp(param, control)

fit_bench <- res$benchmark

str(fit_bench)
