## To dig into results
## 12/8: find out why the anchored runs 
## do so poorly on the heterogeneous datasets

## NEED TO RUN DIAGNOSTICS:
## - why did oracle and IRT-M fail for log-normal?
## - what happened to the anchored heterogeneous runs:
## (why are oracle and theta results so poor?)
## probably the heterogeneous anchor creation is are failing somewhere

library(ggplot2)
library(dplyr)
library(purrr)

## Load sim_init() for the simulation
## utilities and helper functions:
source("./sim_init.R")

## Load and extract data

## A run with heterogeneous data and extreme distributions
#res <- readRDS("results/objects/experiment_2025-12-07.rds")

# Heterogeneous data; no log-normal or power-law
res <- readRDS("results/objects/experiment_2025-12-10.rds")

results <- res$results
control <- res$control
param_grid <- res$param_grid

## Dataframe:

## Flatten to a dataframe:
df <- purrr::map2_dfr(
  results,                  # Data containing model metrics
  seq_along(results),       # Indices to match with param_grid
  function(method_list, i) {
    
    # Get the corresponding parameters for this iteration
    param_df <- as.data.frame(param_grid[i, , drop = FALSE])
    param_df$run_id <- i  # Add run_id for reference
    
    # Loop over each model in the method_list (e.g., "irtm_wrapper", "oracle", "unconstrained")
    map_dfr(names(method_list), function(method) {
      # Extract the metrics for the current model
      metrics <- method_list[[method]]
      
      # Convert metrics to a dataframe
      metrics_df <- as.data.frame(metrics)
      
      # Add a column to identify the model (method)
      metrics_df$method <- method
      
      # Combine the parameters with the model's metrics
      bind_cols(param_df, metrics_df)
    })
  }
)

# worst heterogeneous: 
# run 194, theta MSE ~6.7!
bad_hetero <- df %>%
  filter(dist_pattern == "hetero_balanced", 
         method == "irtm_wrapper",
         theta_mse > 4) %>%
  slice(1)  # Pick the worst one

## paired "good" run (mse <1 & same dimensions and sample size)
good_homo <- df %>%
  filter(dist_pattern == "normal",
         method == "irtm_wrapper",
         theta_mse < 1,
         N == bad_hetero$N,  # Match sample size
         K == bad_hetero$K, # match number of items
         d == bad_hetero$d) %>%  # Match dimensions
  slice(1)

# Step 2: Regenerate data with exact parameters
regenerate_and_check_anchors <- function(params_row, control) {
  
  # Recreate data
  dist_type <- resolve_dist_type(params_row$dist_pattern, params_row$K)
  data <- generate_dataset(
    N = params_row$N,
    K = params_row$K,
    d = params_row$d,
    dist_type = dist_type,
    lambda_zero_pct = control$lambda_zero_pct,
    seed = control$seed + params_row$sim
  )
  
  # Generate anchors the way irtm_wrapper does
  anchors <- pair_gen_anchors_continuous_columnwise(
    M = data$M,
    Y_data = data$Y
  )
  
  # Diagnostic output
  list(
    data = data,
    anchors = anchors,
    Y_range = apply(data$Y, 2, range),
    anchor_range = apply(anchors$Yfake, 2, range),
    dist_vec = data$dist_vec
  )
}

target_param_bad = param_grid[bad_hetero$run_id,]
target_param_good = param_grid[good_homo$run_id,]

# Step 3: Compare
bad_diag <- regenerate_and_check_anchors(target_param_bad, control)
good_diag <- regenerate_and_check_anchors(target_param_good, control)

# Step 4: Visualize
par(mar=c(4,4,2,1))  # smaller margins
par(mfrow=c(2,2))
# Bad run: data ranges
barplot(bad_diag$Y_range[2,] - bad_diag$Y_range[1,], 
        main="Bad run: Data ranges by column")
# Bad run: anchor ranges
barplot(bad_diag$anchor_range[2,] - bad_diag$anchor_range[1,],
        main="Bad run: Anchor ranges")
# Good run: data ranges  
barplot(good_diag$Y_range[2,] - good_diag$Y_range[1,],
        main="Good run: Data ranges")
# Good run: anchor ranges
barplot(good_diag$anchor_range[2,] - good_diag$anchor_range[1,],
        main="Good run: Anchor ranges")

### Checking anchor coverage:

#Dimensionality and M structure
print(paste("Bad run: d =", bad_hetero$d, "K =", bad_hetero$K))
print(paste("Good run: d =", good_homo$d, "K =", good_homo$K))

# Which items have zero anchor range?
zero_items_bad <- which((bad_diag$anchor_range[2,] - bad_diag$anchor_range[1,]) < 0.01)
zero_items_good <- which((good_diag$anchor_range[2,] - good_diag$anchor_range[1,]) < 0.01)

print("Bad run - Zero anchor items:")
print(zero_items_bad)
for(k in zero_items_bad) {
  print(paste("Item", k, "M-matrix:"))
  print(bad_diag$data$M[,,k])
  print(paste("True lambda:", bad_diag$data$true_lambda[k,]))
}

print("Good run - Zero anchor items:")
print(zero_items_good)
for(k in zero_items_good) {
  print(paste("Item", k, "M-matrix:"))
  print(good_diag$data$M[,,k])
  print(paste("True lambda:", good_diag$data$true_lambda[k,]))
}


## Did the bad runs break MCMC:

# Run the full diagnostic I suggested earlier to check M-patterns
# But NOW also check convergence for both runs

# First, verify they have the same M-pattern structure
bad_data <- generate_dataset(
  N = bad_hetero$N, K = bad_hetero$K, d = bad_hetero$d,
  dist_type = resolve_dist_type(bad_hetero$dist_pattern, bad_hetero$K),
  seed = control$seed + bad_hetero$sim
)

good_data <- generate_dataset(
  N = good_homo$N, K = good_homo$K, d = good_homo$d,
  dist_type = resolve_dist_type(good_homo$dist_pattern, good_homo$K),
  seed = control$seed + good_homo$sim
)

# Check if M-matrices are identical
cat("M-matrices identical?", all.equal(bad_data$M, good_data$M), "\n")

# Check lambda correlation - this is where they differ!
cat("\nBad run lambda_corr:", bad_hetero$lambda_corr, "\n")
cat("Good run lambda_corr:", good_homo$lambda_corr, "\n")

# The lambda_corr difference (0.47 vs 0.92) suggests label switching 
# or that the model just can't recover loadings well with hetero data

# Check: Do the heterogeneous distributions break the IRT model assumptions?
# Plot the actual Y values for both
par(mar=c(3,3,1,1)) 
par(mfrow=c(2,1))
boxplot(bad_data$Y, main="Bad hetero: Y distributions", ylim=c(-5,25))
boxplot(good_data$Y, main="Good homo: Y distributions", ylim=c(-5,25))

##Ok- so item 6 is a big outlier
## indistribution:
## what is item 6? Log-normal
cat("Bad hetero dist_vec:\n")
print(bad_data$dist_vec)
cat("\nItem6 distribution:", bad_data$dist_vec[6], "\n")

## How common are log normal and power-law distributions
## in the "bad" runs?

# Check all bad heterogeneous runs
bad_hetero_runs <- df %>%
  filter(dist_pattern %in% c("hetero_balanced", "hetero_extreme"),
         method == "irtm_wrapper",
         theta_mse > 3)  # Define "bad" as theta MSE > 3

# For each bad run, check which distributions it used
check_distributions <- function(run_row, control) {
  dist_type <- resolve_dist_type(run_row$dist_pattern, run_row$K)
  data <- generate_dataset(
    N = run_row$N, K = run_row$K, d = run_row$d,
    dist_type = dist_type,
    seed = control$seed + run_row$sim
  )
  
  data.frame(
    run_id = run_row$run_id,
    theta_mse = run_row$theta_mse,
    has_log_normal = "log_normal" %in% data$dist_vec,
    has_power_law = "power_law" %in% data$dist_vec,
    dist_list = paste(unique(data$dist_vec), collapse=", ")
  )
}

# Check all bad runs
bad_diagnostics <- do.call(rbind, lapply(1:nrow(bad_hetero_runs), function(i) {
  check_distributions(bad_hetero_runs[i,], control)
}))

print(bad_diagnostics)

# Summary
cat("\nBad runs with log_normal:", sum(bad_diagnostics$has_log_normal), 
    "/", nrow(bad_diagnostics), "\n")
cat("Bad runs with power_law:", sum(bad_diagnostics$has_power_law), 
    "/", nrow(bad_diagnostics), "\n")


## Frequency of log-normal and power-law in the good runs:
# Check all good heterogeneous runs
good_hetero_runs <- df %>%
  filter(dist_pattern %in% c("hetero_balanced", "hetero_extreme"),
         method == "irtm_wrapper",
         theta_mse < 1)  # Define "good" as theta MSE < 1

# For each good run, check which distributions it used
check_distributions <- function(run_row, control) {
  dist_type <- resolve_dist_type(run_row$dist_pattern, run_row$K)
  data <- generate_dataset(
    N = run_row$N, K = run_row$K, d = run_row$d,
    dist_type = dist_type,
    seed = control$seed + run_row$sim
  )
  
  data.frame(
    run_id = run_row$run_id,
    theta_mse = run_row$theta_mse,
    has_log_normal = "log_normal" %in% data$dist_vec,
    has_power_law = "power_law" %in% data$dist_vec,
    dist_list = paste(unique(data$dist_vec), collapse=", ")
  )
}

# Check all good runs
good_diagnostics <- do.call(rbind, lapply(1:nrow(good_hetero_runs), function(i) {
  check_distributions(good_hetero_runs[i,], control)
}))

print(good_diagnostics)

# Summary
cat("\ngood runs with log_normal:", 
    sum(good_diagnostics$has_log_normal), 
    "/", nrow(good_diagnostics), "\n")
cat("good runs with power_law:", 
    sum(good_diagnostics$has_power_law), 
    "/", nrow(good_diagnostics), "\n")


cat("\n=== The 2 good runs that handled extreme distributions ===\n")
good_with_extreme <- good_hetero_runs[good_diagnostics$has_log_normal | good_diagnostics$has_power_law,]
print(good_with_extreme[, c("N", "K", "d", "sim", 
                            "theta_mse", "lambda_corr")])
# N- 50, K=5, d= 2,3. So low data sets => less distortion