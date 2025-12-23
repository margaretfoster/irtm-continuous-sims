## --------------------------------------------------------------------
## logging.R
## Simple timestamped logging utilities
## --------------------------------------------------------------------

#' Print a message with timestamp
log_msg <- function(...) {
  ts <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")
  msg <- paste(...)
  cat(sprintf("[%s] %s\n", ts, msg))
  flush.console()
}

#' Print a message only if verbose mode enabled
log_verbose <- function(..., verbose = TRUE) {
  if (verbose) log_msg(...)
}
