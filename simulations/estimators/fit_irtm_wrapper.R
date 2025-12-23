fit_irtm_wrapper <- function(data,
                             constraints,
                             d,
                             nburn,
                             nsamp,
                             thin
                             ) {
  
  Y <- data$Y
  K <- ncol(Y)
  
  #Make sure tht M from data$M has matching
  # item names a Y
  # required by wrapper
  
  item_names <- colnames(Y)
  M_df <- data.frame(item = item_names, stringsAsFactors = FALSE)
  
  for (j in 1:d) {
    M_df[[paste0("dim", j)]] <- data$M[j, j, ]
  }
  
  irt_res <- irt_m(
    Y_in = Y,
    d = d,
    M_matrix = M_df,
    family = "continuous",
    nburn = nburn,
    nsamp = nsamp,
    thin = thin,
    learn_loadings = FALSE
  )
  
  return(irt_res)
}
