#' Stratification for Visual Predictive Check (VPC)
#'
#' specify stratification variables for VPC using this function
#'
#' @title stratify
#' @param o tidyvpc object
#' @param formula formula for stratfication
#' @param data Observed data supplied in \code{observed()} function
#' @param ... Other arguments to include
#' @return Returns updated \code{tidyvpcobj} with stratification formula, stratification column(s), and strat.split datasets which
#'   is \code{obs} split by unique levels of stratification variable(s). Resulting datasets are of class object \code{data.frame}
#'   and \code{data.table}.
#' @examples
#' require(magrittr)
#'
#' vpc <- observed(obs_data, x = TIME, y = DV) %>%
#'   simulated(sim_data, y = DV) %>%
#'   stratify(~GENDER) %>%
#'   binning(NTIME) %>%
#'   vpcstats()
#'
#' # Example with 2-way stratification by GENDER and STUDY.
#'
#' vpc <- vpc %>%
#'   stratify(~ GENDER + STUDY) %>%
#'   binning(bin = "centers", centers = c(1, 3, 5, 7, 10)) %>%
#'   vpcstats()
#'
#' @seealso \code{\link{observed}} \code{\link{simulated}} \code{\link{censoring}} \code{\link{predcorrect}} \code{\link{binning}} \code{\link{binless}} \code{\link{vpcstats}}

#' @export
stratify <- function(o, ...) UseMethod("stratify")

#' @method stratify tidyvpcobj
#' @rdname stratify
#' @export
stratify.tidyvpcobj <- function(o, formula, data = o$data, ...) {
  if (!inherits(formula, "formula")) {
    stop("Expecting a formula")
  }
  flist <- as.list(formula)
  if (length(flist) == 3) {
    lhs <- as.call(c(flist[[1]], flist[[2]]))
    rhs <- as.call(c(flist[[1]], flist[[3]]))
    if (flist[[2]] == as.symbol(".")) {
      lhsmf <- NULL
    } else {
      lhsmf <- as.data.table(model.frame(lhs, data))
    }
    if (flist[[3]] == as.symbol(".")) {
      rhsmf <- NULL
    } else {
      rhsmf <- as.data.table(model.frame(rhs, data))
    }
    if (is.null(lhsmf) && is.null(rhsmf)) {
      stop("Invalid stratification formula: no variables specified")
    }
    strat <- cbind(lhsmf, rhsmf)
  } else {
    strat <- as.data.table(model.frame(formula, data))
  }

  reserved.names <- c(
    "x",
    "y",
    "ypc",
    "pred",
    "blq",
    "lloq",
    "repl",
    "bin",
    "xbin",
    "qname",
    "lo",
    "md",
    "hi",
    "nobs",
    "xmedian",
    "xmean",
    "xmin",
    "xmax",
    "xmid",
    "xleft",
    "xright",
    "xcenter"
  )
  if (any(names(strat) %in% reserved.names)) {
    stop(paste0(
      "The names of used for stratification must not include: ",
      paste0(reserved.names, collapse = ", ")
    ))
  }

  o <- .own(o, "obs")
  o$obs[, names(strat) := strat]

  strat.split <- split(o$obs, strat)

  strat.split <- strat.split[lapply(strat.split, NROW) > 0]

  update(o, strat = strat, strat.split = strat.split, strat.formula = formula)
}
