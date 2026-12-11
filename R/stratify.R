#' Stratification for Visual Predictive Check (VPC)
#'
#' specify stratification variables for VPC using this function
#'
#' @title stratify
#' @param o tidyvpc object
#' @param formula formula for stratfication. With unpaired rows
#'   (\code{simulated(paired = FALSE)}) the formula is evaluated in the
#'   simulated data as well: its variables must be columns of both data sets,
#'   and the simulated data may hold no value that the observed data lack.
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
  # The stratification variables of a data set, and which of them go in the
  # rows and which in the columns of the facets of a plot (the left and the
  # right side of the formula)
  frames <- function(data) {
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
    list(strat = strat, layout = layout)
  }
  fr <- frames(data)
  strat <- fr$strat
  layout <- fr$layout

  reserved.names <- c(
    "x",
    "y",
    "ypc",
    "pred",
    "blq",
    "lloq",
    "alq",
    "uloq",
    "miss",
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

  # With unpaired rows the simulated rows have strata of their own.
  if (.unpaired(o)) {
    simdata <- o$simdata
    o$simstrat <- .simStrat(strat, tryCatch(
      frames(simdata)$strat,
      error = function(e) {
        stop(
          "The stratification variables could not be evaluated in the ",
          "simulated data (", conditionMessage(e), "). With unpaired rows ",
          "(simulated(paired = FALSE)), they must be columns of the ",
          "simulated data as well.",
          call. = FALSE
        )
      }
    ))
  }

  o <- .own(o, "obs")
  o$obs[, names(strat) := strat]

  groups <- .stratGroups(strat)
  strat.split <- lapply(groups, function(i) o$obs[i])

  update(o,
    strat = strat, strat.split = strat.split, strat.formula = formula,
    strat.layout = layout
  )
}

# The stratification variables of the simulated rows of an object with
# unpaired rows, checked against those of the observed rows (`strat`) and
# given the types of the observed variables, so that the strata of the two
# data sets can be joined.
.simStrat <- function(strat, simstrat) {
  for (nm in names(strat)) {
    ov <- strat[[nm]]
    sv <- simstrat[[nm]]
    if (anyNA(sv)) {
      stop(
        sprintf(
          "The stratification variable `%s` contains missing values (NA) in the simulated data.",
          nm
        ),
        call. = FALSE
      )
    }
    new <- setdiff(unique(as.character(sv)), unique(as.character(ov)))
    if (length(new) > 0) {
      stop(
        sprintf(
          paste0(
            "The stratification variable `%s` has the value %s in the ",
            "simulated data, which is not in the observed data."
          ),
          nm, paste(utils::head(new, 3), collapse = ", ")
        ),
        call. = FALSE
      )
    }
    if (is.factor(ov)) {
      sv <- factor(as.character(sv), levels = levels(ov))
    } else if (is.character(ov)) {
      sv <- as.character(sv)
    } else if (is.numeric(ov) && is.numeric(sv)) {
      storage.mode(sv) <- storage.mode(ov)
    }
    data.table::set(simstrat, j = nm, value = sv)
  }
  simstrat
}

# The stratum labels of the rows `rows` of the stratification variables
# `strat`: the levels joined by "." (as split() names them), and each level
# prefixed by its variable and "_" ("GENDER_F.STUDY_Study A").
.stratLabels <- function(strat, rows) {
  lev <- lapply(strat, function(v) as.character(v[rows]))
  list(
    plain = do.call(paste, c(unname(lev), sep = ".")),
    prefixed = do.call(
      paste,
      c(Map(function(nm, l) paste0(nm, "_", l), names(lev), lev), sep = ".")
    )
  )
}

# The rows of each stratum (every combination of the levels of the
# stratification variables that occurs), in the order of
# split(rows, interaction(strat)): the first variable varies fastest. Rows
# are grouped on the variables themselves, not on their joined names, which
# can coincide for different strata (A = 1, B = 5.5 and A = 1.5, B = 5 both
# join to "1.5.5"). The groups are named by their levels joined by "."; when
# those names are not unique, by the levels prefixed by their variable.
.stratGroups <- function(strat) {
  n <- nrow(strat)
  id <- rep(0, n)
  mult <- 1
  for (v in strat) {
    f <- as.factor(v)
    id <- id + (as.integer(f) - 1) * mult
    mult <- mult * nlevels(f)
  }
  groups <- unname(split(seq_len(n), id))
  lab <- .stratLabels(strat, vapply(groups, function(i) i[1], integer(1)))
  names(groups) <- if (anyDuplicated(lab$plain)) lab$prefixed else lab$plain
  groups
}
