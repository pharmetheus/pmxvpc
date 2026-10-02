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
  x <- xmin <- xmax <- bin <- NULL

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

  # Compute xleft and xright
  f2 <- function(xmin, xmax) {
    xmin <- c(xmin, xmax[length(xmax)])
    xmax <- c(xmin[1], xmax)
    breaks <- 0.5 * (xmin + xmax)
    xleft <- breaks[-length(breaks)]
    xright <- breaks[-1]
    xcenter <- 0.5 * (xleft + xright)
    data.table(xleft, xright, xcenter)
  }
  if (by.strata && !is.null(o$strat)) {
    bi <- o$obs[, f1(x), by = o$.stratbin]
    setkeyv(bi, c(names(o$strat), "xmin"))
    bi[, c(.SD, f2(xmin, xmax)), by = names(o$strat)]
  } else {
    bi <- o$obs[, f1(x), by = bin]
    setkeyv(bi, "xmin")
    bi <- cbind(bi, bi[, f2(xmin, xmax)])
    bi <- bi[unique(o$.stratbin), on = "bin"]
    setkeyv(bi, "xmin")
    bi[,
      c(names(o$.stratbin), setdiff(names(bi), names(o$.stratbin))),
      with = FALSE
    ]
  }
}
