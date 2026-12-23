## Evaluate a call of the compiled engine. With verbose = FALSE, whatever the engine
## prints to the console is captured and discarded; messages, warnings and errors are
## not affected.
engine_call <- function(expr, verbose = TRUE) {
  if (!is.logical(verbose) || length(verbose) != 1L || is.na(verbose))
    stop("verbose must be TRUE or FALSE")
  if (verbose) return(expr)
  value <- NULL
  utils::capture.output(value <- expr)
  value
}
