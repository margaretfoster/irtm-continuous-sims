## In diagnosing the poor performane
## of extreme distributions, 
## concern that the M-Matrix has less coverage than it should

## now that we improved the results; checking the
## M-coverage again:

library(ggplot2)
library(dplyr)
library(purrr)

res <- readRDS("results/objects/experiment_2025-12-10.rds")

results <- res$results
control <- res$control
param_grid <- res$param_grid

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

## Strategy: pull a "good" run (very low MSE)
## Check for loss of anchor coverage
## if the good runs lose anchor coverage too
## maybe not a problem

good_new <- df %>%
  filter(dist_pattern == "hetero_balanced",
         method == "irtm_wrapper",
         theta_mse < 0.5,
         N == 500, d == 2) %>%  # Best case scenario
  slice(1)

# Regenerate and check anchors
dist_type <- resolve_dist_type(good_new$dist_pattern, good_new$K)
data_good <- generate_dataset(
  N = good_new$N, K = good_new$K, d = good_new$d,
  dist_type = dist_type,
  seed = control$seed + good_new$sim
)

anchors_good <- pair_gen_anchors_continuous_columnwise(
  M = data_good$M,
  Y_data = data_good$Y
)

# Check for zero-range items
anchor_ranges <- apply(anchors_good$Yfake, 2, function(x) max(x) - min(x))
zero_items <- which(anchor_ranges < 0.01)

cat("Good run (N=500, d=2, hetero_balanced):\n")
cat("Items with zero anchor range:", length(zero_items), "/", good_new$K, "\n")
cat("Which items:", zero_items, "\n")
cat("Theta MSE:", good_new$theta_mse, "\n")

# Check M-pattern duplication
M_patterns <- lapply(1:dim(data_good$M)[3], function(k) data_good$M[,,k])
unique_patterns <- unique(M_patterns)
cat("Unique M-patterns:", length(unique_patterns), "/ K =", good_new$K, "\n")

##%%%%%%%%%%%%% Lambda coverage is terrible %%%%%%%%%%%%%%#

## digging into the "good run" that has
#lambda_coverage = 0.025 
## but lambda_corr of 0.965

## plot true lambda vs estimated lambda
## for run id 333