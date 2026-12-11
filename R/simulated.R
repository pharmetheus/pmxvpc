#' Specify simulated dataset and variables for VPC
#'
#' The simulated function is used for specifying simulated input data and variables for VPC. Note: Simulated data must not
#' contain missing DV and may require subsetting \code{MDV == 0} before generating VPC. The ordering of observed and simulated
#' data must also be consistent, with replicates in simulated data stacked on top of each other. In a VPC of data with dropout,
#' the simulated records after the simulated dropout of a subject are kept and declared with \code{\link{dropout}}.
#'
#' @title simulated
#' @param o tidyvpcobj
#' @param data data.frame or data.table of simulated data
#' @param ysim numeric y-variable, typically named DV
#' @param check optional; the columns to check against the observed data, to
#'   catch simulated data that is not in the order of the observed data. Give
#'   the names of the columns, bare or as strings, for example
#'   \code{check = c(ID, TIME)}. Each column must be in both the observed and
#'   the simulated data. In every replicate the column must equal the observed
#'   column row by row, or \code{simulated()} stops with an error that gives
#'   the column, the replicate, the first row that differs and the two values.
#'   Numeric columns may differ by a relative \code{1e-4}, because a NONMEM
#'   table writes a number with fewer digits than the data file (five
#'   significant digits is the default); other columns must be identical, and
#'   a missing value equals a missing value. The default \code{NULL} checks
#'   nothing beyond the number of rows.
#' @param paired logical. With the default \code{TRUE}, every replicate of the
#'   simulated data has the rows of the observed data, in the same order
#'   (paired rows). With \code{FALSE} the simulated data have rows of their
#'   own (unpaired rows), see Details.
#' @param xsim the x-variable of the simulated rows, typically named TIME.
#'   Required with \code{paired = FALSE}, and not used otherwise.
#' @param repl the replicate of each simulated row, typically named REP.
#'   Required with \code{paired = FALSE}, and not used otherwise.
#' @param ... Not used; must be empty. An unknown or misspelt named argument is an error.
#' @details \strong{Unpaired rows.} With \code{paired = FALSE} the simulated
#'   data need not have the rows of the observed data: the subjects can be
#'   simulated at other times, the number of rows can differ between the
#'   replicates, and records can be absent, for example the records after a
#'   simulated dropout. Two cases are common. In the first, the observed data
#'   hold only the records with an observation, and the simulated data hold
#'   every planned record, as in a study with dropout. In the second, the
#'   simulations were made in other software than the estimation, from a data
#'   set of their own.
#'   Everything that pmxvpc takes from the observed row with paired rows is
#'   then read from the simulated data as well:
#'   \itemize{
#'   \item the x-variable (\code{xsim}) and the replicate (\code{repl});
#'   \item the stratification variables of \code{\link{stratify}};
#'   \item a limit of quantification given as a variable to
#'   \code{\link{observed}} or \code{\link{censoring}}: a simulated value is
#'   censored against the limit of its own row;
#'   \item the prediction of \code{\link{predcorrect}}, see the argument
#'   \code{median.pred} there;
#'   \item a variable to bin on. With a binning method, a simulated row gets
#'   the bin of the observed data whose interval holds its x-variable, see
#'   \code{\link{binning}}.
#'   }
#'   \code{stratify()}, \code{binning()} and \code{predcorrect()} must come
#'   after \code{simulated(paired = FALSE)}. The simulated subjects should be
#'   the observed subjects, with their doses and covariates, and the times of
#'   the simulated records of a bin should be similar to the observed times:
#'   the VPC compares the observed and the simulated values of a bin as they
#'   are.
#'
#'   With unpaired rows, \code{\link{dropout}} takes a flag for either data
#'   set, and needs none for a data set in which the records after dropout are
#'   absent. Binned VPCs of continuous data are supported.
#'   \code{\link{binless}}, categorical VPCs, \code{\link{npde}},
#'   \code{\link{refcorrect}}, \code{\link{refcorrectCFB}} and the argument
#'   \code{check} need paired rows.
#' @return A \code{tidyvpcobj} containing simulated dataset \code{sim} formatted with columns \code{x}, \code{y}, and \code{repl} which indicates the replicate number.
#'  With paired rows the column \code{x} is used from the \code{observed()} function. Resulting dataset is of class \code{data.frame} and \code{data.table}.
#' @examples
#' require(magrittr)
#'
#' vpc <- observed(obs_data, x = TIME, yobs = DV) %>%
#'   simulated(sim_data, ysim = DV)
#'
#' # stop if the simulated data is not in the order of the observed data
#' vpc <- observed(obs_data, x = TIME, yobs = DV) %>%
#'   simulated(sim_data, ysim = DV, check = c(ID, TIME))
#'
#' # Unpaired rows: the simulated data have rows of their own. In
#' # dropout_sim_unpaired the records after the simulated dropout are absent,
#' # and the observed data hold only the records with an observation.
#' obs <- dropout_obs[dropout_obs$MISS == 0, ]
#' vpc <- observed(obs, x = TIME / 168, yobs = CFB) %>%
#'   simulated(dropout_sim_unpaired,
#'     ysim = CFB, paired = FALSE, xsim = TSIM / 168, repl = REP
#'   ) %>%
#'   binning(bin = TIME / 168) %>%
#'   vpcstats()
#'
#' @seealso \code{\link{observed}} \code{\link{censoring}} \code{\link{stratify}} \code{\link{predcorrect}} \code{\link{binning}} \code{\link{binless}} \code{\link{vpcstats}}

#' @export
simulated <- function(o, ...) UseMethod("simulated")

#' @rdname simulated
#' @export
simulated.tidyvpcobj <- function(o, data, ysim, check = NULL, paired = TRUE,
                                 xsim, repl, ...) {
  rlang::check_dots_empty()
  if (!isTRUE(paired) && !isFALSE(paired)) {
    stop("`paired` must be TRUE or FALSE.", call. = FALSE)
  }
  if (!paired) {
    if (!is.null(rlang::enexpr(check))) {
      stop(
        "`check` cannot be used with paired = FALSE: the simulated rows are ",
        "not compared with the observed rows.",
        call. = FALSE
      )
    }
    return(.simulatedUnpaired(
      o, data,
      ysim = if (!missing(ysim)) rlang::enquo(ysim),
      xsim = if (!missing(xsim)) rlang::enquo(xsim),
      repl = if (!missing(repl)) rlang::enquo(repl)
    ))
  }
  if (!missing(xsim) || !missing(repl)) {
    stop(
      "`xsim` and `repl` are for paired = FALSE. With paired rows the ",
      "x-variable and the replicates are those of the observed rows.",
      call. = FALSE
    )
  }
  simdata <- copy(data)
  simdata <- setDT(simdata)

  if (missing(ysim)) {
    stop("`ysim` must be specified: the simulated y-variable.", call. = FALSE)
  }
  ysim <- rlang::eval_tidy(rlang::enquo(ysim), data)
  check <- .checkColumns(rlang::enexpr(check), rlang::caller_env(), names(data))
  obs <- o$obs
  x <- obs$x
  if (length(ysim) != nrow(simdata)) {
    stop(
      sprintf(
        "`ysim` has length %d but the simulated data has %d rows.",
        length(ysim), nrow(simdata)
      ),
      call. = FALSE
    )
  }
  if (length(ysim) == 0 || length(ysim) %% nrow(obs) != 0) {
    stop(
      sprintf(
        paste0(
          "The simulated data has %d rows, which is not a whole multiple of ",
          "the %d rows of the observed data. The simulated data must hold ",
          "complete replicates of the observed data, stacked on top of each other."
        ),
        length(ysim), nrow(obs)
      ),
      call. = FALSE
    )
  }
  nrep <- length(ysim) / nrow(obs)
  .checkReplicates(nrep)
  .checkAlignment(check, o$data, simdata, nrep)
  repl <- rep(1:nrep, each = nrow(obs))

  sim <- data.table(x, y = ysim, repl)

  update(o, sim = sim, simdata = simdata)
}

# Internal: simulated(paired = FALSE). The simulated data have rows of their
# own: the x-variable and the replicate are read from the simulated data, and
# so are the limits of quantification and the PRED given to observed().
# `ysim`, `xsim` and `repl` are quosures, NULL when the argument is not given.
.simulatedUnpaired <- function(o, data, ysim, xsim, repl) {
  if (is.null(ysim)) {
    stop("`ysim` must be specified: the simulated y-variable.", call. = FALSE)
  }
  if (is.null(xsim)) {
    stop(
      "`xsim` must be specified with paired = FALSE: the x-variable of the ",
      "simulated rows, for example xsim = TIME.",
      call. = FALSE
    )
  }
  if (is.null(repl)) {
    stop(
      "`repl` must be specified with paired = FALSE: the replicate of the ",
      "simulated rows, for example repl = REP.",
      call. = FALSE
    )
  }
  if (!is.null(o$strat)) {
    stop(
      "stratify() must come after simulated(paired = FALSE): the strata are ",
      "read from the simulated data as well.",
      call. = FALSE
    )
  }
  if (!is.null(o$vpc.method)) {
    stop(
      "binning() must come after simulated(paired = FALSE): the simulated ",
      "rows get their bins from their own x-variable.",
      call. = FALSE
    )
  }
  simdata <- copy(data)
  simdata <- setDT(simdata)
  n <- nrow(simdata)
  value <- function(quo, name) {
    v <- rlang::eval_tidy(quo, data)
    if (length(v) != n || n == 0) {
      stop(
        sprintf("`%s` has length %d but the simulated data has %d rows.", name, length(v), n),
        call. = FALSE
      )
    }
    v
  }
  y <- value(ysim, "ysim")
  x <- value(xsim, "xsim")
  r <- value(repl, "repl")
  if (anyNA(r)) {
    stop("`repl` has missing values: every simulated row needs a replicate.", call. = FALSE)
  }
  .checkReplicates(length(unique(r)))

  o <- update(o, sim = data.table(x = x, y = y, repl = r), simdata = simdata, paired = FALSE)
  .simSide(o)
}

# Internal: PsN requires at least 20 simulated samples; fewer give prediction
# intervals that are not meaningful. The warning can be switched off with the
# internal option `pmxvpc.min_replicates_warning = FALSE` (used by the test
# suite, which runs with few replicates for speed); it is not a user feature.
.checkReplicates <- function(nrep) {
  if (nrep < 2) {
    stop(
      paste0(
        "The simulated data holds only one replicate. At least two ",
        "replicates are needed to compute prediction intervals, and 20 or ",
        "more are recommended."
      ),
      call. = FALSE
    )
  }
  if (nrep < 20 && !isFALSE(getOption("pmxvpc.min_replicates_warning"))) {
    warning(
      sprintf(
        paste0(
          "The simulated data holds only %d replicates. PsN requires at ",
          "least 20 simulated samples: with fewer, the intervals across ",
          "replicates are not meaningful."
        ),
        nrep
      ),
      call. = FALSE
    )
  }
  invisible(TRUE)
}

# Internal: the column names given in `check`. A bare name, or c() of bare names
# or strings, names columns; a bare name that is not a column of the simulated
# data but a variable holding strings, and any other expression, is evaluated
# and must give a character vector.
.checkColumns <- function(expr, env, cols) {
  if (is.null(expr)) {
    return(NULL)
  }
  as_name <- function(e) {
    if (is.symbol(e)) as.character(e) else if (is.character(e) && length(e) == 1) e else NULL
  }
  out <- NULL
  if (is.call(expr) && identical(expr[[1]], quote(c))) {
    parts <- lapply(as.list(expr)[-1], as_name)
    if (length(parts) > 0 && !any(vapply(parts, is.null, logical(1)))) {
      out <- unlist(parts)
    }
  } else {
    out <- as_name(expr)
    if (is.symbol(expr) && !out %in% cols && exists(out, envir = env)) {
      out <- NULL
    }
  }
  if (is.null(out)) {
    out <- eval(expr, env)
  }
  if (!is.character(out) || length(out) == 0 || anyNA(out)) {
    stop(
      "`check` must name columns of the data, for example `check = c(ID, TIME)`.",
      call. = FALSE
    )
  }
  unique(out)
}

# Internal: the relative tolerance for numeric columns in `check`. A NONMEM table
# writes five significant digits by default, a rounding error of up to 5e-5.
.alignTol <- 1e-4

# Internal: stop if a column in `check` differs between the observed data and
# any replicate of the simulated data. One vectorised comparison per column over
# all replicates: the observed column is recycled along the stacked simulated
# column.
.checkAlignment <- function(check, obsdata, simdata, nrep) {
  if (is.null(check)) {
    return(invisible(TRUE))
  }
  for (col in check) {
    if (!col %in% names(obsdata)) {
      stop(sprintf("The `check` column `%s` is not in the observed data.", col), call. = FALSE)
    }
    if (!col %in% names(simdata)) {
      stop(sprintf("The `check` column `%s` is not in the simulated data.", col), call. = FALSE)
    }
    ov <- obsdata[[col]]
    sv <- simdata[[col]]
    n <- length(ov)
    if (is.numeric(ov) && is.numeric(sv)) {
      ovr <- rep_len(ov, length(sv))
      eq <- sv == ovr | abs(sv - ovr) <= .alignTol * pmax(abs(sv), abs(ovr))
      same <- eq %in% TRUE | (is.na(sv) & is.na(ovr))
    } else {
      ovr <- rep_len(as.character(ov), length(sv))
      svc <- as.character(sv)
      same <- (is.na(svc) & is.na(ovr)) | (!is.na(svc) & !is.na(ovr) & svc == ovr)
    }
    bad <- which(!same)
    if (length(bad) > 0) {
      i <- bad[1]
      stop(
        sprintf(
          paste0(
            "The simulated data does not match the observed data in column ",
            "`%s`: replicate %d, row %d has simulated value %s and observed ",
            "value %s. Each replicate must have the same rows in the same ",
            "order as the observed data."
          ),
          col, (i - 1) %/% n + 1, (i - 1) %% n + 1,
          format(sv[i], digits = 15), format(ov[(i - 1) %% n + 1], digits = 15)
        ),
        call. = FALSE
      )
    }
  }
  invisible(TRUE)
}
