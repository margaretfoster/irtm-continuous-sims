# IRT-M Continuous Sampler Simulations

This directory contains simulation scripts used to test and validate the continuous extension of the IRT-M sampler currently under development.

The simulations are intended to stress-test behavior under different latent-trait and item-parameter distributions before finalizing code for integration into the package.

## Contents

### Simulation

### Exploratory Notes
- **/analysis/exploratory_notes.d**  
  Running commentary, diagnostics, plots, and early analysis from simulation runs.

## Replication Simulations

Until the updated sampler is fully merged and installed as a package, load the local development version directly with:

```r
devtools::load_all("path/to/IRTM-package")
```
The two main scripts are `sim_main.R` and `sim_init.R`. 

`sim_main.R` launches parallel workers for the simulation;
`sim_init.R` loads the constituent and helper scripts.
 `config_grid_dev.R` encodes the simulation conditions.
 `/estimators/fit_irtm_wrapper.R` is our main `irt_m()` implementation
 We benchmark against `estimators/fit_unconstrained.R`.
 
`estimators/` has additional scripts that are helpful, but not presented in the results:

- `estimators/fit_oracle.R` uses the `irtm_()` wrapper with M-matrices coded from the ground truth simulations. It is primarily intended as a benchmark for designs with misspecified M-matrix coding.
- `estimators/fit_benchmark.R` and `estimators/fit_benchmarkLearnSigma.R` avoid the `irtm_()` wrapper and instead call the `M_constrained_irt_continuous()` function that has fewer checks on structure. These models take advantage of the wrapper's ability to fix true thetas for certain observed rows.