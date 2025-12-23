fit_irtMAnchors <- function(data, constraints, d, nburn, nsamp, thin, progress = FALSE) {
  M_constrained_irt_continuous(
    Y = constraints$Yall,
    d = d,
    M = data$M,
    theta_fix = constraints$x,
    which_fix = constraints$ind,
    nburn = nburn,
    nsamp = nsamp,
    thin = thin,
    learn_Sigma = TRUE,
    display_progress = progress
  )
}
