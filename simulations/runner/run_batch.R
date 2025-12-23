## Run batch loops over rows of param grid
## Times the run
## Calls run_one_sim for each row
## collects results in a list
run_batch <- function(config) {
  results <- list()
  
  for (i in seq_len(nrow(config$param_grid))) {
    param <- config$param_grid[i,]
    message("Running sim ", i, "/", nrow(config$param_grid))
    start <- Sys.time()
    
    out <- run_one_sim(param, config$control)
    
    results[[i]] <- list(
      param = param,
      results = out,
      runtime = as.numeric(Sys.time() - start, units = "secs")
    )
  }
  
  results
}
