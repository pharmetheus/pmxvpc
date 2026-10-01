#' Specify observed dataset and variables for VPC
#'
#' The observed function is the first function in the vpc piping chain and is used for specifying observed data and variables for VPC. Note: Observed
#' data must not contain missing DV and may require subsetting \code{MDV == 0} before generating VPC.
#'
#' @title observed
#' @param o data.frame or data.table of observation data
#' @param x numeric x-variable, typically named TIME
#' @param yobs numeric y-variable, typically named DV
#' @param pred population prediction variable, typically named PRED
#' @param blq logical variable indicating below limit of quantification
#' @param lloq number or numeric variable in data indicating the lower limit of quantification
#' @param alq logical variable indicating above limit of quantification
#' @param uloq number or numeric variable in data indicating the upper limit of
#'   quantification. \code{blq}, \code{lloq}, \code{alq} and \code{uloq} are
#'   the arguments of \code{\link{censoring}}, which describes their use;
#'   declaring them here or there gives the same result.
#' @param logDV if \code{TRUE} DV and PRED values will be exponentiated in the
#'   output. Default is \strong{FALSE}
#' @param ... other arguments
#' @return A \code{tidyvpcobj} containing both original data and observed data formatted with \code{x} & \code{y} variables as specified in function.
#'   Resulting data is of class \code{data.frame} and \code{data.table}.
#' @examples
#'
#' obs_data <- obs_data[MDV == 0]
#' sim_data <- sim_data[MDV == 0]
#'
#' vpc <- observed(obs_data, x = TIME, y = DV)
#'
#' @seealso \code{\link{simulated}} \code{\link{censoring}} \code{\link{stratify}} \code{\link{predcorrect}} \code{\link{binning}} \code{\link{binless}} \code{\link{vpcstats}}
#' @export
observed <- function(o, ...) UseMethod("observed")

#' @rdname observed
#' @export
observed.data.frame <- function(o,
                                x,
                                yobs,
                                pred = NULL,
                                blq = NULL,
                                lloq = -Inf,
                                alq = NULL,
                                uloq = Inf,
                                logDV = FALSE,
                                ...) {
  data <- o

  x <- rlang::eval_tidy(rlang::enquo(x), data)
  yobs <- rlang::eval_tidy(rlang::enquo(yobs), data)
  pred <- rlang::eval_tidy(rlang::enquo(pred), data)
  lloq <- rlang::eval_tidy(rlang::enquo(lloq), data)
  uloq <- rlang::eval_tidy(rlang::enquo(uloq), data)
  blq <- rlang::eval_tidy(rlang::enquo(blq), data)
  alq <- rlang::eval_tidy(rlang::enquo(alq), data)

  obs <- data.table(x, y = yobs, blq, lloq, alq, uloq)

  o <- structure(list(data = data), class = "tidyvpcobj")
  o <- update(o, obs = obs, pred = pred, lnDV = logDV)
  censoring(o)
}
