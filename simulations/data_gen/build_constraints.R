build_constraints <- function(data, d, A = 10) {
  
  # x: hard orientation anchors
  # becomes part of y_fake
  ## Creates 2* num dimensions fake
  ## respondents that are strongly anchored (artificially so)
  # creates vectors with extreme values on on dimensions:
  
  # eg: d= 3,  x1 = [10, 0, 0 ]; x2= [-10, 0, 0], x3= [0,10,0]...
  x <- list()
  j <- 1
  for (k in 1:d) {
    v <- rep(0, d)
    v[k] <- A
    x[[as.character(j)]] <-  v 
    j <- j+1
    x[[as.character(j)]] <- -v
    j <- j+1
  }
  ind <- 1:(2*d)
  
  # z: benchmark anchors (use first rows of true theta)
  # only for "benchmark" simulation: assumes that you have theta ground truth
  z <- list()
  j <- 1
  for (k in 1:d) {
    z[[as.character(j)]] <- data$true_theta[k,]
    j <- j+1
    z[[as.character(j)]] <- data$true_theta[k,]
    j <- j+1
  }
  
  # fake Y rows for anchor rows (set to zero; values unused)
  y_fake <- matrix(0, 2*d, ncol(data$Y))
  
  # combined data
  Yall <- rbind(y_fake, data$Y)
  
  ## label the anchor rows for clarity later:
  row_is_fake = c(rep(TRUE, 2*d), rep(FALSE, nrow(data$Y)))
  
  
  list(
    x = x,
    z = z,
    ind = ind,
    Yall = Yall,
    n_fake = 2*d,
    row_is_fake = row_is_fake
    
  )
}
