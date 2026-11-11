#' Obtain information about the bins from a VPC object.
#' @param o An object.
#' @param ... Not used; must be empty. An unknown or misspelt named argument is an error.
#' @return A `data.table` containing the following columns:
#' \itemize{
#'   \item \code{nobs}: the number of observed data points in the bin
#'   \item \code{xmedian}: the median x-value of the observed data points in the bin
#'   \item \code{xmean}: the mean x-value of the observed data points in the bin
#'   \item \code{xmax}: the maximum x-value of the observed data points in the bin
#'   \item \code{xmin}: the minimum x-value of the observed data points in the bin
#'   \item \code{xmid}: the value halfway between `xmin` and `xmax`.
#'   x-value of the observed data points in the bin
#'   \item \code{xleft}: the value halfway between the minimum x-value of the
#'   current bin and the maximum x-value of the previous bin to the left (for
#'   the left-most bin it is the minimum x-value).
#'   \item \code{xright}: the value halfway between the maximum x-value of the
#'   current bin and the minimum x-value of the next bin to the right (for the
#'   right-most bin it is the maximum x-value).
#'   \item \code{xcenter}: the value halfway between `xleft` and `xright`.
#' }
#' The rows are in the order of the bins: by the value of the bin when the bins
#' are labelled by numbers (as when binning on a variable such as the nominal
#' time, or with `"pam"` and `"centers"`), otherwise by the median x-value.
#'
#' Bins on a variable can overlap in x (the actual times around a nominal time
#' vary), and then there is no gap between a bin and the next to put the
#' boundary in. If any bins overlap, `xleft` and `xright` are instead the value
#' halfway between the median x-values of neighbouring bins (and, as before,
#' the smallest and the largest x-value at the two ends), so that the bins
#' follow each other without gaps or overlaps; `xcenter` is still halfway
#' between them. `vpcplot()` uses `xleft` and `xright` for the boxes of a binned
#' VPC and for the boundaries that it marks.
#' In addition, if statification was performed, the stratification columns will
#' be included as well.
#' @examples
#' require(magrittr)
#'
#' obs <- obs_data[MDV == 0]
#' sim <- sim_data[MDV == 0]
#'
#' vpc <- observed(obs, x = TIME, yobs = DV) %>%
#'   simulated(sim, ysim = DV) %>%
#'   binning(bin = "eqcut", nbins = 6)
#'
#' bininfo(vpc)
#' @export
bininfo <- function(o, ...) UseMethod("bininfo")

#' @describeIn bininfo Method for \code{tidyvpcobj}.
#' @param by.strata Should the calculations be done by strata? Defaults to what
#'  was specified when the binning was done.
#' @export
bininfo.tidyvpcobj <- function(o, by.strata = o$bin.by.strata, ...) {
  rlang::check_dots_empty()
  x <- xmin <- xmax <- xmedian <- bin <- .ord <- NULL

  f1 <- function(x) {
    # median() returns an integer or a double depending on the group size
    x <- as.numeric(x)
    nobs <- sum(!is.na(x))
    xmedian <- median(x, na.rm = TRUE)
    xmean <- mean(x, na.rm = TRUE)
    xmin <- min(x, na.rm = TRUE)
    xmax <- max(x, na.rm = TRUE)
    xmid <- 0.5 * (xmin + xmax)
    data.table(nobs, xmedian, xmean, xmin, xmax, xmid)
  }

  # The order of the bins: by the bin value when the bins are labelled by
  # numbers (bins on a variable such as the nominal time, or the centres of
  # "pam"/"centers"), otherwise by the median x. Bins on a variable can overlap
  # in x, so sorting them by their smallest x would not follow the bins.
  bin.order <- function(bin, xmedian) {
    v <- suppressWarnings(as.numeric(as.character(bin)))
    if (anyNA(v)) xmedian else v
  }

  # Compute xleft and xright. For bins that do not overlap: halfway between the
  # maximum x of a bin and the minimum x of the next. When bins overlap, there
  # is no gap to put the boundary in: halfway between the median x of
  # neighbouring bins instead. The outer limits are the smallest and the largest
  # x either way.
  f2 <- function(xmin, xmax, xmedian) {
    n <- length(xmin)
    if (n > 1 && any(xmax[-n] > xmin[-1])) {
      breaks <- c(min(xmin), 0.5 * (xmedian[-n] + xmedian[-1]), max(xmax))
    } else {
      breaks <- 0.5 * (c(xmin, xmax[n]) + c(xmin[1], xmax))
    }
    xleft <- breaks[-length(breaks)]
    xright <- breaks[-1]
    xcenter <- 0.5 * (xleft + xright)
    data.table(xleft, xright, xcenter)
  }
  if (by.strata && !is.null(o$strat)) {
    bi <- o$obs[, f1(x), by = o$.stratbin]
    bi[, .ord := bin.order(bin, xmedian), by = names(o$strat)]
    setorderv(bi, c(names(o$strat), ".ord"))
    bi <- bi[, c(.SD, f2(xmin, xmax, xmedian)), by = names(o$strat)]
    bi[, .ord := NULL]
    bi[]
  } else {
    bi <- o$obs[, f1(x), by = bin]
    bi[, .ord := bin.order(bin, xmedian)]
    setorderv(bi, ".ord")
    bi <- cbind(bi, bi[, f2(xmin, xmax, xmedian)])
    bi <- bi[unique(o$.stratbin), on = "bin"]
    setorderv(bi, ".ord")
    bi[, .ord := NULL]
    bi[,
      c(names(o$.stratbin), setdiff(names(bi), names(o$.stratbin))),
      with = FALSE
    ]
  }
}
