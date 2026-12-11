#' Print a \code{tidyvpcobj}.
#' @param x An object.
#' @param ... Further arguments can be specified but are ignored.
#' @return Returns \code{x} invisibly.
#' @export
print.tidyvpcobj <- function(x, ...) {
  if (!is.null(x$sim)) {
    nrep <- if (.unpaired(x)) length(unique(x$sim$repl)) else nrow(x$sim) / nrow(x$obs)
    if (isTRUE(x$cor)) {
      cat(paste(x$cortype, "corrected "))
    }
    cat(sprintf("VPC with %d replicates", nrep), "\n")
  }
  cat(
    sprintf("Stratified by: %s", paste0(names(x$strat), collapse = ", ")),
    "\n"
  )
  if (.unpaired(x)) {
    cat(sprintf(
      "Unpaired rows: %d observed records and %d simulated records\n",
      nrow(x$obs), nrow(x$sim)
    ))
  }
  if (.dropoutDeclared(x)) {
    cat(sprintf(
      "Dropout flags: %d of %d observed records and %d of %d simulated records\n",
      sum(.obsMiss(x)), nrow(x$obs), sum(.simMiss(x)), nrow(x$sim)
    ))
  }
  if (!is.null(x$stats)) {
    print(x$stats)
  }
  invisible(x)
}
