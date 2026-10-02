#' Stratification for Visual Predictive Check (VPC)
#'
#' specify stratification variables for VPC using this function
#'
#' @title stratify
#' @param o tidyvpc object
#' @param formula formula for stratfication
#' @param data Observed data supplied in \code{observed()} function
#' @param ... Not used; must be empty. An unknown or misspelt named argument is an error.
#' @return Returns updated \code{tidyvpcobj} with stratification formula, stratification column(s), and strat.split datasets which
#'   is \code{obs} split by unique levels of stratification variable(s). Resulting datasets are of class object \code{data.frame}
#'   and \code{data.table}.
#' @examples
#' require(magrittr)
#'
#' base <- observed(obs_data, x = TIME, yobs = DV) %>%
#'   simulated(sim_data, ysim = DV)
#'
#' vpc <- base %>%
#'   stratify(~GENDER) %>%
#'   binning(NTIME) %>%
#'   vpcstats()
#'
#' # Example with 2-way stratification by GENDER and STUDY. stratify() must
#' # come before binning(), so start again from the unbinned object.
#'
#' vpc <- base %>%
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
  rlang::check_dots_empty()
  if (!inherits(formula, "formula")) {
    stop("Expecting a formula")
  }
  if (!is.null(o$vpc.method)) {
    stop(
      "stratify() must be called before binning() (or binless()): call stratify() first.",
      call. = FALSE
    )
  }
  flist <- as.list(formula)
  # Which stratification variables go in the rows and which in the columns of
  # the facets of a plot (the left and the right side of the formula)
  layout <- list(rows = character(), cols = character())
  if (length(flist) == 3) {
    lhs <- as.call(c(flist[[1]], flist[[2]]))
    rhs <- as.call(c(flist[[1]], flist[[3]]))
    if (flist[[2]] == as.symbol(".")) {
      lhsmf <- NULL
    } else {
      lhsmf <- as.data.table(model.frame(lhs, data, na.action = na.pass))
    }
    if (flist[[3]] == as.symbol(".")) {
      rhsmf <- NULL
    } else {
      rhsmf <- as.data.table(model.frame(rhs, data, na.action = na.pass))
    }
    if (is.null(lhsmf) && is.null(rhsmf)) {
      stop("Invalid stratification formula: no variables specified")
    }
    strat <- cbind(lhsmf, rhsmf)
    layout <- list(rows = names(lhsmf), cols = names(rhsmf))
  } else {
    strat <- as.data.table(model.frame(formula, data, na.action = na.pass))
    layout$cols <- names(strat)
  }

  reserved.names <- c(
    "x",
    "y",
    "ypc",
    "pred",
    "blq",
    "lloq",
    "alq",
    "uloq",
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

  has.na <- vapply(strat, anyNA, logical(1))
  if (any(has.na)) {
    stop(
      sprintf(
        "The stratification variable%s %s contain%s missing values (NA). Remove or recode them before stratify().",
        if (sum(has.na) > 1) "s" else "",
        paste0("`", names(strat)[has.na], "`", collapse = ", "),
        if (sum(has.na) > 1) "" else "s"
      ),
      call. = FALSE
    )
  }

  o <- .own(o, "obs")
  o$obs[, names(strat) := strat]

  strat.split <- split(o$obs, strat)

  strat.split <- strat.split[lapply(strat.split, NROW) > 0]

  update(o,
    strat = strat, strat.split = strat.split, strat.formula = formula,
    strat.layout = layout
  )
}
