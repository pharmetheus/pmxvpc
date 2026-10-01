#' Prediction corrected Visual Predictive Check (pcVPC)
#'
#' Specify prediction variable for pcVPC
#'
#' @title predcorrect
#' @param o tidyvpc object
#' @param pred prediction variable in observed data
#' @param data observed data supplied in \code{observed()} function
#' @param ... Other arguments to include
#' @param log logical indicating whether DV was modeled in logarithimic scale
#' @return Updates \code{tidyvpcobj} with required information to performing prediction correction which include \code{predcor} logical indicating whether
#'   prediction corrected VPC is to be performed, \code{predcor.log} logical indicating whether the DV is on a log-scale, and the \code{pred} prediction
#'   column from the original data.
#' @examples
#' require(magrittr)
#'
#' obs_data <- obs_data[MDV == 0]
#' sim_data <- sim_data[MDV == 0]
#'
#' # Add PRED variable to observed data from first replicate of
#' # simulated data
#'
#' obs_data$PRED <- sim_data[REP == 1, PRED]
#'
#' vpc <- observed(obs_data, x = TIME, y = DV) %>%
#'   simulated(sim_data, y = DV) %>%
#'   binning(bin = NTIME) %>%
#'   predcorrect(pred = PRED) %>%
#'   vpcstats()
#'
#' # For binless loess prediction corrected, use predcorrect() before
#' # binless() and set loess.ypc = TRUE. Currently fails with "object 'obs' not
#' # found" (known bug B5), so it is not run.
#' \dontrun{
#' vpc <- observed(obs_data, x = TIME, y = DV) %>%
#'   simulated(sim_data, y = DV) %>%
#'   predcorrect(pred = PRED) %>%
#'   binless(loess.ypc = TRUE) %>%
#'   vpcstats()
#' }
#'
#' @seealso \code{\link{observed}} \code{\link{simulated}} \code{\link{censoring}} \code{\link{stratify}} \code{\link{binning}} \code{\link{binless}} \code{\link{vpcstats}}

#' @export
predcorrect <- function(o, ...) UseMethod("predcorrect")

#' @rdname predcorrect
#' @export
predcorrect.tidyvpcobj <- function(o, pred, data = o$data, log = FALSE, ...) {
  ypc <- y <- NULL

  if (missing(pred)) {
    pred <- o$pred
  } else {
    pred <- rlang::eval_tidy(rlang::enquo(pred), data)
  }
  if (is.null(pred)) {
    stop("No pred specified")
  }

  o <- .own(o, c("obs", "sim"))
  stratbin <- o$.stratbin # create loess predcorrect argument in function if want to use below stop because binless comes after predcorrect
  # if (is.null(stratbin)) {
  #     stop("Need to specify binning before pred correction. For binless method set argument loess.ypc = TRUE.")
  # }

  mpred <- data.table(stratbin, pred)
  mpred <- mpred[, mpred := median(pred), by = stratbin]
  mpred <- mpred$mpred

  if (log) {
    o$obs[, ypc := (mpred - pred) + y]
    o$sim[, ypc := (mpred - pred) + y]
  } else {
    o$obs[, ypc := (mpred / pred) * y]
    o$sim[, ypc := (mpred / pred) * y]
  }

  update(o, cor = TRUE, cor.log = log, cortype = "Prediction", pred = pred)
}

#' No pred correction for Visual Predictive Check (VPC)
#'
#' Optional function to use indicating no pred correction for VPC.
#'
#' @title nopredcorrect
#' @param o tidyvpcobj
#' @param ... other arguments to include
#' @export
nopredcorrect <- function(o, ...) UseMethod("nopredcorrect")

#' @rdname nopredcorrect
#' @export
nopredcorrect.tidyvpcobj <- function(o, ...) {
  update(o, cor = FALSE)
}
