# Helper function to create heterogeneous distribution patterns
create_dist_pattern <- function(K, pattern = "random") {
  all_types <- c("normal", "heavy_t", "skewed", "bounded", "mixture", "power_law", "log_normal")
  
  switch(
    pattern,
    "random" = sample(all_types, K, replace = TRUE),
    "balanced" = rep(all_types, length.out = K),
    "half_half" = c(rep("normal", K/2), rep("heavy_t", K/2)),
    "thirds" = c(rep("normal", K/3), rep("skewed", K/3), rep("mixture", K/3)),
    "extreme_mix" = sample(c("normal", "power_law", "log_normal"), K, replace = TRUE),
    stop("Unknown pattern: ", pattern)
  )
}