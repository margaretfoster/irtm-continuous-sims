
fit_benchmark <- function(data, 
                          constraints,
                          d, nburn,
                          nsamp,
                          thin, 
                          progress = FALSE) {
  
  irt_res <- M_constrained_irt_continuous(
    Y = constraints$Yall,
    d = d,
    M = NULL,
    theta_fix = constraints$z, #true theta for some rows of data
    which_fix = constraints$ind, #index of rows for the benchmark anchor
    nburn = nburn,
    nsamp = nsamp,
    thin = thin,
    learn_Sigma = FALSE,
    learn_Omega = FALSE,
    display_progress = progress
  )
  
  return(irt_res)
}
