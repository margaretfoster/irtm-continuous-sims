fit_unconstrained <- function(data,
                              d,
                              nburn,
                              nsamp, 
                              thin, progress = FALSE) {
  irt_res <- irt_m(
    Y_in = data$Y,
    d = d,
    M_matrix = NULL,  # No M-matrix
    family = "continuous",
    nburn = nburn,
    nsamp = nsamp,
    thin = thin
  )
  
  return(irt_res)
}
