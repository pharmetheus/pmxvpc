#' Specify simulated dataset and variables for VPC
#'
#' The simulated function is used for specifying simulated input data and variables for VPC. Note: Simulated data must not
#' contain missing DV and may require subsetting \code{MDV == 0} before generating VPC. The ordering of observed and simulated
#' data must also be consistent, with replicates in simulated data stacked on top of each other.
#'
#' @title observed
#' @param o tidyvpcobj
#' @param data data.frame or data.table of simulated data
#' @param ysim numeric y-variable, typically named DV
#' @param ... other arguments
#' @return A \code{tidyvpcobj} containing simulated dataset \code{sim} formatted with columns \code{x}, \code{y}, and \code{repl} which indicates the replicate number.
#'  The column \code{x} is used from the \code{observed()} function. Resulting dataset is of class \code{data.frame} and \code{data.table}.
#' @examples
#' require(magrittr)
#'
#' vpc <- observed(obs_data, x = TIME, y = DV) %>%
#'   simulated(sim_data, y = DV)
#'
#' @seealso \code{\link{observed}} \code{\link{censoring}} \code{\link{stratify}} \code{\link{predcorrect}} \code{\link{binning}} \code{\link{binless}} \code{\link{vpcstats}}

#' @export
simulated <- function(o, ...) UseMethod("simulated")

#' @rdname simulated
#' @export
simulated.tidyvpcobj <- function(o, data, ysim, ...) {
  simdata <- copy(data)
  simdata <- setDT(simdata)

  ysim <- rlang::eval_tidy(rlang::enquo(ysim), data)
  obs <- o$obs
  x <- obs$x
  nrep <- length(ysim) / nrow(obs)
  repl <- rep(1:nrep, each = nrow(obs))

  sim <- data.table(x, y = ysim, repl)

  update(o, sim = sim, simdata = simdata)
}
