#' Print a \code{tidyvpcobj}.
#' @param x An object.
#' @param ... Further arguments can be specified but are ignored.
#' @return Returns \code{x} invisibly.
#' @export
print.tidyvpcobj <- function(x, ...) {
  if (!is.null(x$sim)) {
    nrep <- nrow(x$sim) / nrow(x$obs)
    if (isTRUE(x$cor)) {
      cat(paste(x$cortype, "corrected "))
    }
    cat(sprintf("VPC with %d replicates", nrep), "\n")
  }
  cat(
    sprintf("Stratified by: %s", paste0(names(x$strat), collapse = ", ")),
    "\n"
  )
  if (!is.null(x$stats)) {
    print(x$stats)
  }
  invisible(x)
}
