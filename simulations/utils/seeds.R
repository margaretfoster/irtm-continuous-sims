## --------------------------------------------------------------------
## seeds.R
## Utilities for reproducible and parallel-safe seeds
## --------------------------------------------------------------------

#' Set global RNG kind for safe parallel reproducibility
init_rng <- function() {
  RNGkind("L'Ecuyer-CMRG")
  set.seed(6889)   # default across the entire simulation
}

#' Derive a deterministic seed for each line in the sim
#' param sim_index integer simulation index (e.g., i in run_batch)
#' param base_seed integer stable base for reproducibility
#' return numeric seed value
sim_seed <- function(sim_index, base_seed = 111) {
  # ensure integer overflow doesn’t happen
  as.integer((base_seed + sim_index) %% .Machine$integer.max)
}
