## Takes:
## one param grid row
## the control params
## Then it:
## Generates data
## runs the simulation
## evaluates results
## Collects results and params in a list

run_one_sim <- function(param, control) {
  
  data <- generate_dataset(
    N = param$N,
    K = param$K,
    d = param$d,
    ## calls helper above:
    dist_type = resolve_dist_type(param$dist_pattern, param$K),
    lambda_zero_pct = control$lambda_zero_pct,
    seed = control$seed + param$sim
  )
  
  # In your simulation control:
  methods <- c(
    "oracle",          # Perfect M-matrix (true signs)
    "irtm_wrapper",    # Estimated M-matrix (from theory)
    "unconstrained"    # No M-matrix (baseline)
  )
  
  out <- list()
  
  for (method in control$methods) {
    
    log_msg("Evaluating ", method)
    fit_fun <- get(paste0("fit_", method))
    
    # All methods now use same call signature
    fit <- fit_fun(
      data = data,
      d = param$d,
      nburn = control$nburn,
      nsamp = control$nsamp,
      thin = control$thin
    )
    
    # Evaluate (no need to pass constraints anymore)
    out[[method]] <- tryCatch(
      evaluate_estimator(
        fit = fit,
        data = data,
        method_name = method
      ),
      error = function(e) {
        stop(
          sprintf(
            "Metric failure in method '%s': %s", 
            method, 
            e$message
          ),
          call. = FALSE
        )
      }
    )
  }
  
out
}