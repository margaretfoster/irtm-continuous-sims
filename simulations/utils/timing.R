## --------------------------------------------------------------------
## timing.R
## Simple timing helpers for simulations
## --------------------------------------------------------------------

#' Start a timer object
start_timer <- function() {
  list(start = Sys.time())
}

#' End a timer and return elapsed time in seconds
stop_timer <- function(timer) {
  end <- Sys.time()
  as.numeric(end - timer$start, units = "secs")
}

#' Time how long an expression takes
#'
#' @param expr expression to evaluate
#' @return a list with $value and $elapsed
with_timing <- function(expr) {
  start <- Sys.time()
  value <- eval.parent(substitute(expr))
  elapsed <- as.numeric(Sys.time() - start, units = "secs")
  list(value = value, elapsed = elapsed)
}
