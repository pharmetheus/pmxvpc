#' Specify simulated dataset and variables for VPC
#'
#' The simulated function is used for specifying simulated input data and variables for VPC. Note: Simulated data must not
#' contain missing DV and may require subsetting \code{MDV == 0} before generating VPC. The ordering of observed and simulated
#' data must also be consistent, with replicates in simulated data stacked on top of each other.
#'
#' @title simulated
#' @param o tidyvpcobj
#' @param data data.frame or data.table of simulated data
#' @param ysim numeric y-variable, typically named DV
#' @param ... Not used; must be empty. An unknown or misspelt named argument is an error.
#' @return A \code{tidyvpcobj} containing simulated dataset \code{sim} formatted with columns \code{x}, \code{y}, and \code{repl} which indicates the replicate number.
#'  The column \code{x} is used from the \code{observed()} function. Resulting dataset is of class \code{data.frame} and \code{data.table}.
#' @examples
#' require(magrittr)
#'
#' vpc <- observed(obs_data, x = TIME, yobs = DV) %>%
#'   simulated(sim_data, ysim = DV)
#'
#' @seealso \code{\link{observed}} \code{\link{censoring}} \code{\link{stratify}} \code{\link{predcorrect}} \code{\link{binning}} \code{\link{binless}} \code{\link{vpcstats}}

#' @export
simulated <- function(o, ...) UseMethod("simulated")

#' @rdname simulated
#' @export
simulated.tidyvpcobj <- function(o, data, ysim, ...) {
  rlang::check_dots_empty()
  simdata <- copy(data)
  simdata <- setDT(simdata)

  if (missing(ysim)) {
    stop("`ysim` must be specified: the simulated y-variable.", call. = FALSE)
  }
  ysim <- rlang::eval_tidy(rlang::enquo(ysim), data)
  obs <- o$obs
  x <- obs$x
  if (length(ysim) != nrow(simdata)) {
    stop(
      sprintf(
        "`ysim` has length %d but the simulated data has %d rows.",
        length(ysim), nrow(simdata)
      ),
      call. = FALSE
    )
  }
  if (length(ysim) == 0 || length(ysim) %% nrow(obs) != 0) {
    stop(
      sprintf(
        paste0(
          "The simulated data has %d rows, which is not a whole multiple of ",
          "the %d rows of the observed data. The simulated data must hold ",
          "complete replicates of the observed data, stacked on top of each other."
        ),
        length(ysim), nrow(obs)
      ),
      call. = FALSE
    )
  }
  nrep <- length(ysim) / nrow(obs)
  .checkReplicates(nrep)
  repl <- rep(1:nrep, each = nrow(obs))

  sim <- data.table(x, y = ysim, repl)

  update(o, sim = sim, simdata = simdata)
}

# Internal: PsN requires at least 20 simulated samples; fewer give prediction
# intervals that are not meaningful. The warning can be switched off with the
# internal option `pmxvpc.min_replicates_warning = FALSE` (used by the test
# suite, which runs with few replicates for speed); it is not a user feature.
.checkReplicates <- function(nrep) {
  if (nrep < 2) {
    stop(
      paste0(
        "The simulated data holds only one replicate. At least two ",
        "replicates are needed to compute prediction intervals, and 20 or ",
        "more are recommended."
      ),
      call. = FALSE
    )
  }
  if (nrep < 20 && !isFALSE(getOption("pmxvpc.min_replicates_warning"))) {
    warning(
      sprintf(
        paste0(
          "The simulated data holds only %d replicates. PsN requires at ",
          "least 20 simulated samples: with fewer, the intervals across ",
          "replicates are not meaningful."
        ),
        nrep
      ),
      call. = FALSE
    )
  }
  invisible(TRUE)
}
