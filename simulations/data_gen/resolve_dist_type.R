## helper function to convert incoming 
## distribution types & map 
## the heterogeneous types
resolve_dist_type <- function(pattern, K) {
  ## no log normal or right-tailed
  if (pattern == "hetero_balanced") { 
    rep(c("normal", "heavy_t", "skewed", "bounded", "mixture"), length.out = K)
  } else if (pattern == "hetero_moderate") {
    rep(c("normal", "skewed", "mixture"), length.out = K)
  } else { #homogenous case-- no mixed
    pattern
  }
}