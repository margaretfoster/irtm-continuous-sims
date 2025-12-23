#!/usr/bin/env Rscript
## -------------------------------------------------------------------
## sim_main.R
## Master control script for IRTM simulations
##
## Run via:
##    Rscript sim_main.R
## or
##    source("sim_main.R") in RStudio
## -------------------------------------------------------------------

# Ensure reproducibility of the parallel RNG streams
RNGkind("L'Ecuyer-CMRG")

# Set working directory to script location 
## rather than RStudio's current working directory
this_file <- parent.frame(2)$ofile %||% rstudioapi::getSourceEditorContext()$path
setwd(dirname(this_file))

# -------------------------------------------------------------------
# 1. Load parallel libraries
# -------------------------------------------------------------------
library(future)
library(future.apply)
library(progressr) # progress with future.apply:

# Configure parallel backend
plan(multisession, workers = 6)

# -------------------------------------------------------------------
# 2. Source initialization (loads config + all functions)
# -------------------------------------------------------------------
source("./sim_init.R")   # loads all functions; creates config

# Confirm configuration visible
message("Loaded config: ", nrow(config$param_grid), " param sets")

# Timestamped output file
timestamp <- format(Sys.time(), "%Y-%m-%d")
outfile <- file.path("results/objects", 
                     paste0("experiment_", timestamp, ".rds"))

# -------------------------------------------------------------------
# 3. Run simulations in parallel
# -------------------------------------------------------------------
message("Starting parallel simulation run at ", Sys.time())

with_progress({
  p <- progressor(steps = nrow(config$param_grid))
  results <- future_lapply(
    X = seq_len(nrow(config$param_grid)),
    future.seed = TRUE,  # Parallel-safe RNG
    FUN = function(i) {
      # Re-load code inside worker
      source("./sim_init.R")
      
      param   <- config$param_grid[i,]
      control <- config$control
      
      message("Worker running sim ", i)
      
      run_one_sim(param, control)
    }
  )
} #close progress }
)## close with_progress ()

# -------------------------------------------------------------------
# 4. Save output
# -------------------------------------------------------------------
saveRDS(
  list(
    results = results,
    param_grid = config$param_grid,
    control = config$control
  ),
  outfile
)
message("Saved results to: ", outfile)

message("Simulation run complete at ", Sys.time())