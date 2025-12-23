## ---------------------------------------------------------------------
## init.R – master loader for IRT-M simulation framework
## loads required packages; sources function modules
## loads sim configurations (config + param grid)
## ---------------------------------------------------------------------

## ---- 1. Set working directory ---------------------------------------
## (Optional, but useful if launching from RStudio)
root <- here::here("simulations")

## ---- 2. Load required packages --------------------------------------
packages <- c(
  "mvtnorm", "coda", "nimble", "pscl"
)

#respect the work to make nible and pscl
# don't want hundreds of loading messages
suppressPackageStartupMessages({
  lapply(packages, require, character.only = TRUE)
})

## Load local IRTM:
devtools::load_all("~/Dropbox/IRTM-Pkg/IRTM")



## ---- 3. Source utility modules --------------------------------------
source(file.path(root, "utils", "logging.R"))
source(file.path(root, "utils", "timing.R"))
source(file.path(root, "utils", "seeds.R"))

## ---- 4. Data generation modules --------------------------------------
source(file.path(root, "data_gen", "generate_Y.R"))
source(file.path(root, "data_gen", "generate_dataset.R"))
source(file.path(root, "data_gen", "create_dist_pattern.R"))
source(file.path(root, "data_gen", "resolve_dist_type.R"))
source(file.path(root, "data_gen", "build_constraints.R"))

## ---- 5. Estimators ---------------------------------------------------
source(file.path(root, "estimators", "fit_oracle.R")) #irtm with true lambda
source(file.path(root, "estimators", "fit_unconstrained.R"))
#source(file.path(root, "estimators", "fit_irtM.R"))
#source(file.path(root, "estimators", "fit_irtAnchors.R"))
#source(file.path(root, "estimators", "fit_irtMAnchors.R"))
source(file.path(root, "estimators", "fit_irtm_wrapper.R"))

## ---- 6. Metrics ------------------------------------------------------
source(file.path(root, "metrics", "mse.R"))
source(file.path(root, "metrics", "coverage.R"))
source(file.path(root, "metrics", "align_theta.R"))#remove fake points if needed
source(file.path(root, "metrics", "validate_theta_dims.R"))
source(file.path(root, "metrics", "diagnostics.R"))
source(file.path(root, "metrics", "evaluate_estimator.R"))

## ---- 7. Runner -------------------------------------------------------
source(file.path(root, "runner", "run_one_sim.R"))
source(file.path(root, "runner", "run_batch.R"))
source(file.path(root, "runner", "config_grid_dev.R")) ## small run to test

## ---- 8. Global configuration -----------------------------------------
## Loads parameter grids
## Loads control which handles run-setup parameters (nsamp, seed, model to run)
config <- load_sim_config()  # defined in config_grid.R

message("Simulation environment initialized.")
