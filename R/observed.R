#' Specify observed dataset and variables for VPC
#'
#' The observed function is the first function in the vpc piping chain and is used for specifying observed data and variables for VPC. Note: Observed
#' data must not contain missing DV and may require subsetting \code{MDV == 0} before generating VPC. The one exception is a VPC of data
#' with dropout: the observed data then keep a row for each planned record after the dropout of a subject, with a missing DV or any
#' placeholder, and the rows are declared with \code{\link{dropout}}. \code{\link{addPlannedRows}} adds such rows to observed data
#' that hold only the records with an observation.
#'
#' @title observed
#' @param o data.frame or data.table of observation data
#' @param x numeric x-variable, typically named TIME. A missing value of
#'   \code{x} is an error: remove the record or fill in \code{x} first.
#' @param yobs numeric y-variable, typically named DV
#' @param pred population prediction variable, typically named PRED
#' @param blq logical variable indicating below limit of quantification
#' @param lloq number or numeric variable in data indicating the lower limit of quantification
#' @param alq logical variable indicating above limit of quantification
#' @param uloq number or numeric variable in data indicating the upper limit of
#'   quantification. \code{blq}, \code{lloq}, \code{alq} and \code{uloq} are
#'   the arguments of \code{\link{censoring}}, which describes their use;
#'   declaring them here or there gives the same result. A finite
#'   \code{lloq} (\code{uloq}) switches censoring on, and without \code{blq}
#'   (\code{alq}) the records with \code{DV < lloq} (\code{DV > uloq}) are
#'   flagged.
#' @param logDV if \code{TRUE} DV and PRED values will be exponentiated in the
#'   output. Default is \strong{FALSE}
#' @param ... Not used; must be empty. An unknown or misspelt named argument is an error.
#' @return A \code{tidyvpcobj} containing both original data and observed data formatted with \code{x} & \code{y} variables as specified in function.
#'   Resulting data is of class \code{data.frame} and \code{data.table}.
#' @examples
#'
#' obs_data <- obs_data[MDV == 0]
#' sim_data <- sim_data[MDV == 0]
#'
#' vpc <- observed(obs_data, x = TIME, yobs = DV)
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
  rlang::check_dots_empty()
  data <- o

  if (missing(x)) {
    stop("`x` must be specified: the x-variable (x = NULL if there is none).", call. = FALSE)
  }
  if (missing(yobs)) {
    stop("`yobs` must be specified: the observed y-variable.", call. = FALSE)
  }

  # The expressions of the limits and of the PRED are kept: with unpaired
  # rows (simulated(paired = FALSE)) they are evaluated in the simulated data
  # as well.
  simq <- list(
    pred = rlang::enquo(pred), lloq = rlang::enquo(lloq), uloq = rlang::enquo(uloq)
  )
  x <- rlang::eval_tidy(rlang::enquo(x), data)
  yobs <- rlang::eval_tidy(rlang::enquo(yobs), data)
  pred <- rlang::eval_tidy(rlang::enquo(pred), data)
  lloq <- rlang::eval_tidy(rlang::enquo(lloq), data)
  uloq <- rlang::eval_tidy(rlang::enquo(uloq), data)
  blq <- rlang::eval_tidy(rlang::enquo(blq), data)
  alq <- rlang::eval_tidy(rlang::enquo(alq), data)

  n <- nrow(data)
  .checkLength(x, "x", n, allow.null = TRUE)
  .checkLength(yobs, "yobs", n)
  .checkLength(pred, "pred", n, allow.null = TRUE)
  .checkLength(blq, "blq", n, allow.null = TRUE)
  .checkLength(alq, "alq", n, allow.null = TRUE)
  .checkLength(lloq, "lloq", n, allow.scalar = TRUE)
  .checkLength(uloq, "uloq", n, allow.scalar = TRUE)
  .checkMissingX(x)

  obs <- data.table(x, y = yobs, blq, lloq, alq, uloq)

  o <- structure(list(data = data), class = "tidyvpcobj")
  o <- update(o, obs = obs, pred = pred, lnDV = logDV, .simq = simq)
  censoring(o)
}

# Internal: an argument of observed() must have one value per row of the
# observed data (or, where allow.scalar, a single value).
.checkLength <- function(value, name, n, allow.null = FALSE, allow.scalar = FALSE) {
  if (is.null(value)) {
    if (allow.null) {
      return(invisible(TRUE))
    }
    stop(sprintf("`%s` must be specified.", name), call. = FALSE)
  }
  len <- NROW(value)
  if (len == n || (allow.scalar && len == 1)) {
    return(invisible(TRUE))
  }
  stop(
    sprintf(
      "`%s` has length %d but the observed data has %d rows; it must have %s.",
      name, len, n,
      if (allow.scalar) sprintf("length 1 or %d", n) else sprintf("length %d", n)
    ),
    call. = FALSE
  )
}

# Internal: a record with a missing x has no place on the x-axis of a VPC,
# and PsN has no rule for it either. Before 1.4.0 the outcome depended on the
# binning (kept, left out with a warning, or an error in binless()); it is now
# an error here.
.checkMissingX <- function(x) {
  if (is.null(x) || !anyNA(x)) {
    return(invisible(TRUE))
  }
  miss <- which(is.na(x))
  stop(
    sprintf(
      "`x` has %d missing %s in the observed data; the first is in row %d. Remove these records or fill in `x` before observed().",
      length(miss), if (length(miss) == 1) "value" else "values", miss[1]
    ),
    call. = FALSE
  )
}
