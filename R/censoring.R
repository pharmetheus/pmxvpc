#' Censoring observed data for Visual Predictive Check (VPC)
#'
#' Specify censoring variables or censoring value for VPC using this function
#'
#' @title censoring
#' @param o tidyvpc object
#' @param blq logical variable based on DV value to derive a logical TRUE/FALSE
#'   column in the data, e.g. \code{blq = DV < 10}, where 10 is the
#'   user-specified LLOQ value. LLOQ value can also be specified using lloq
#'   column in the data, e.g. \code{blq = DV < LLOQ}, where LLOQ is a column
#'   present in both observed and simulated data with the lloq value(s). For
#'   complex lloq definition (e.g. study specific or compound specific), user
#'   must use the latter option (LLOQ value predefined in a data column) instead
#'   of providing a complex logical expression.
#' @param lloq lloq variable if present in observed data. Either use numeric to
#'   specify lloq value (e.g. \code{lloq = 10}) or specify a column in both
#'   observed and simulated data that contains lloq value(s) (e.g. \code{lloq =
#'   LLOQ})
#' @param alq logical variable indicating above limit of quantification
#' @param uloq number or numeric variable in data indicating the upper limit of
#'   quantification
#' @param data observed data supplied in \code{observed()} function
#' @param ... Other arguments to include
#' @return Updates \code{obs} \code{data.frame} in \code{tidypcobj} with
#'   censored values for observed data which includes \code{lloq} and
#'   \code{uloq} specified values for lower/upper limit of quantification.
#'   Logicals for \code{blq} and \code{alq} are returned which indicate whether
#'   the DV value lies below/above limit of quantification.
#' @examples
#' require(magrittr)
#'
#' vpc <- observed(obs_data, x = TIME, y = DV) %>%
#'   simulated(sim_data, y = DV) %>%
#'   censoring(blq = (DV < 50), lloq = 50) %>%
#'   binning(bin = "pam", nbins = 5) %>%
#'   vpcstats()
#'
#' # Using LLOQ variable in data with different values of LLOQ by Study:
#'
#' # The simulated data are in the same row order as the observed data, so
#' # STUDY can be copied across.
#' sim_data$STUDY <- rep(obs_data$STUDY, length.out = nrow(sim_data))
#' obs_data$LLOQ <- obs_data[, ifelse(STUDY == "Study A", 50, 25)]
#' sim_data$LLOQ <- sim_data[, ifelse(STUDY == "Study A", 50, 25)]
#'
#' vpc <- observed(obs_data, x = TIME, y = DV) %>%
#'   simulated(sim_data, y = DV) %>%
#'   censoring(blq = (DV < LLOQ), lloq = LLOQ) %>%
#'   stratify(~STUDY) %>%
#'   binning(bin = "kmeans", nbins = 4) %>%
#'   vpcstats()
#'
#' @seealso \code{\link{observed}} \code{\link{simulated}} \code{\link{stratify}} \code{\link{predcorrect}} \code{\link{binning}} \code{\link{binless}} \code{\link{vpcstats}}

#' @export
censoring <- function(o, ...) UseMethod("censoring")

#' @rdname censoring
#' @export
censoring.tidyvpcobj <- function(o, blq, lloq, alq, uloq, data = o$data, ...) {
  if (missing(blq)) {
    blqCond <- NULL
    blq <- o$obs$blq
  } else {
    blqCond <- rlang::enquo(blq)
    blq <- rlang::eval_tidy(rlang::enquo(blq), data)
  }
  if (missing(lloq)) {
    mylloq <- NULL
    lloq <- o$obs$lloq
  } else {
    mylloq <- rlang::enquo(lloq)
    lloq <- rlang::eval_tidy(rlang::enquo(lloq), data)
  }
  if (missing(alq)) {
    alqCond <- NULL
    alq <- o$obs$alq
  } else {
    alqCond <- rlang::enquo(alq)
    alq <- rlang::eval_tidy(rlang::enquo(alq), data)
  }
  if (missing(uloq)) {
    myuloq <- NULL
    uloq <- o$obs$uloq
  } else {
    myuloq <- rlang::enquo(uloq)
    uloq <- rlang::eval_tidy(rlang::enquo(uloq), data)
  }

  if (is.null(blq)) {
    blq <- FALSE
  }
  if (!is.logical(blq)) {
    stop("blq must be of type logical")
  }
  if (any(is.na(blq))) {
    stop("blq cannot contain missing values")
  }
  if (is.null(lloq)) {
    if (any(blq)) {
      stop("No lloq specified for blq")
    }
    lloq <- -Inf
  }
  if (!is.numeric(lloq)) {
    stop("lloq must be of type numeric")
  }
  if (any(blq & (is.na(lloq) | lloq == -Inf))) {
    stop("No lloq specified for blq")
  }

  if (is.null(alq)) {
    alq <- FALSE
  }
  if (!is.logical(alq)) {
    stop("alq must be of type logical")
  }
  if (any(is.na(alq))) {
    stop("alq cannot contain missing values")
  }
  if (is.null(uloq)) {
    if (any(alq)) {
      stop("No uloq specified for alq")
    }
    uloq <- Inf
  }
  if (!is.numeric(uloq)) {
    stop("uloq must be of type numeric")
  }
  if (any(alq & (is.na(uloq) | uloq == Inf))) {
    stop("No uloq specified for alq")
  }

  # A flag or limit is either one value or one value per observation.
  for (nm in c("blq", "lloq", "alq", "uloq")) {
    len <- length(get(nm))
    if (len > 1 && len != nrow(o$obs)) {
      stop(
        nm, " must have length 1 or one value per observed row (",
        nrow(o$obs), "), not ", len
      )
    }
  }

  o <- .own(o, "obs")
  .blq <- blq
  .lloq <- lloq
  .alq <- alq
  .uloq <- uloq
  o$obs[, blq := rep(.blq, len = .N)]
  o$obs[, lloq := rep(.lloq, len = .N)]
  o$obs[, alq := rep(.alq, len = .N)]
  o$obs[, uloq := rep(.uloq, len = .N)]

  update(
    o,
    censoring = TRUE,
    blqCond = blqCond,
    alqCond = alqCond,
    mylloq = mylloq,
    myuloq = myuloq
  )
}
