#' Dropout flags for a Visual Predictive Check (VPC)
#'
#' Declares the records after the dropout of a subject, in the observed and in
#' the simulated data, so that the observed and the simulated percentiles are
#' both taken over the subjects who are still in the study.
#'
#' @details When subjects with a poor response leave a study early, the late
#'   observed percentiles are taken over the subjects who stayed, while the
#'   simulated percentiles are taken over every subject, and a correct model
#'   looks wrong. In a dropout VPC, the simulated records after a simulated
#'   dropout are left out as well.
#'
#'   \strong{The data.} Both data sets hold the planned records after
#'   dropout: the observed data have a row for every observation that was
#'   planned, and every simulated replicate has the same rows in the same
#'   order. A flag marks the records after dropout. In the simulated data the
#'   flag comes from the simulation of the dropout, so it differs between the
#'   replicates. pmxvpc reads the flags as they are given and never derives
#'   them. The observed value of a flagged record is never used: it can be
#'   missing or hold any placeholder. Observed data that hold only the
#'   records with an observation get the planned records after dropout, and
#'   the flag, with \code{\link{addPlannedRows}}.
#'
#'   \strong{The statistics.} In \code{\link{vpcstats}}:
#'   \itemize{
#'   \item The flagged values are left out before the percentiles are
#'   calculated, in the observed data and in each replicate. A replicate
#'   without any value in a bin is left out of the interval of that bin, as in
#'   PsN.
#'   \item \code{pctmiss} is returned: the percentage of flagged records out
#'   of all records of the bin, observed, and its interval over the
#'   replicates. It has the layout of \code{pctblq} and is the check of the
#'   dropout model.
#'   \item \code{pctblq} and \code{pctalq} are taken over the records that are
#'   not flagged. A flagged record is never counted as below or above a limit.
#'   \item The bins, their positions and the median prediction of
#'   \code{\link{predcorrect}} are taken from all records, flagged or not, as
#'   in PsN.
#'   }
#'
#'   \strong{Reference correction.} \code{\link{refcorrect}} and
#'   \code{\link{refcorrectCFB}} calculate the correction from all records
#'   and replicates; the flagged values are left out afterwards, in
#'   \code{vpcstats()}. The reference correction of the independent variable
#'   (\code{IDV_refcorr = TRUE}) cannot be combined with dropout flags.
#'
#'   \code{dropout()} is called after \code{\link{simulated}}. It cannot be
#'   combined with \code{\link{binless}}, with categorical VPCs or with
#'   \code{\link{npde}}.
#'
#'   \strong{Unpaired rows.} With \code{simulated(paired = FALSE)} the
#'   records after dropout can be flagged or absent, in either data set, so
#'   each flag is optional: a data set in which the records after dropout are
#'   absent needs none. Observed data that hold only the records with an
#'   observation, with simulated data that hold every planned record, need
#'   \code{sim} alone. A flagged record is then treated as an absent one,
#'   except that the bins are still formed on all observed rows. \code{pctmiss}
#'   is not computed, because the number of planned records is not known.
#'
#' @title dropout
#' @param o tidyvpc object
#' @param obs logical expression, evaluated in the observed data: \code{TRUE}
#'   for the records after dropout, for example \code{obs = MISS == 1}
#' @param sim logical expression, evaluated in the simulated data given to
#'   \code{\link{simulated}}: \code{TRUE} for the records after dropout, for
#'   example \code{sim = MISS == 1}
#' @param ... Not used; must be empty. An unknown or misspelt named argument is an error.
#' @return Updates \code{tidyvpcobj} with the logical column \code{miss} in
#'   \code{obs} and in \code{sim}.
#' @examples
#' require(magrittr)
#'
#' # dropout_obs and dropout_sim are synthetic. Both hold the planned records
#' # after dropout, with MISS = 1.
#' vpc <- observed(dropout_obs, x = TIME / 168, yobs = CFB) %>%
#'   simulated(dropout_sim, ysim = CFB) %>%
#'   dropout(obs = MISS == 1, sim = MISS == 1) %>%
#'   binning(bin = TIME / 168) %>%
#'   vpcstats()
#' vpcplot(vpc, xlab = "Time (weeks)", ylab = "Change from baseline (%)")
#'
#' # The percentage of records after dropout in each bin
#' vpc$pctmiss
#' @seealso \code{\link{addPlannedRows}} \code{\link{observed}} \code{\link{simulated}} \code{\link{censoring}} \code{\link{binning}} \code{\link{vpcstats}}
#' @export
dropout <- function(o, ...) UseMethod("dropout")

#' @rdname dropout
#' @export
dropout.tidyvpcobj <- function(o, obs, sim, ...) {
  rlang::check_dots_empty()
  miss <- NULL
  if (is.null(o$sim)) {
    stop(
      "dropout() must be called after simulated(): the flags of the ",
      "simulated data are read from the data given to simulated().",
      call. = FALSE
    )
  }
  if (identical(o$vpc.method$method, "binless")) {
    stop(
      "dropout() cannot be used with binless(): a binless VPC does not ",
      "take dropout flags. Use binning().",
      call. = FALSE
    )
  }
  if (isTRUE(o$idv.refcorr)) {
    stop(
      "dropout() cannot be used with a reference correction of the ",
      "independent variable (IDV_refcorr = TRUE).",
      call. = FALSE
    )
  }
  if (.unpaired(o)) {
    return(.dropoutUnpaired(
      o,
      obs = if (!missing(obs)) rlang::enquo(obs),
      sim = if (!missing(sim)) rlang::enquo(sim)
    ))
  }
  if (missing(obs)) {
    stop(
      "`obs` must be given: the flag of the observed records after dropout, ",
      "for example obs = MISS == 1. With a flag in the simulated data alone, ",
      "the observed and the simulated percentiles are taken over different ",
      "subjects.",
      call. = FALSE
    )
  }
  if (missing(sim)) {
    stop(
      "`sim` must be given: the flag of the simulated records after dropout, ",
      "for example sim = MISS == 1. With a flag in the observed data alone, ",
      "the observed and the simulated percentiles are taken over different ",
      "subjects.",
      call. = FALSE
    )
  }
  obsflag <- .dropoutFlag(
    rlang::eval_tidy(rlang::enquo(obs), o$data), "obs", nrow(o$obs), "observed"
  )
  simflag <- .dropoutFlag(
    rlang::eval_tidy(rlang::enquo(sim), o$simdata), "sim", nrow(o$sim), "simulated"
  )

  o <- .own(o, c("obs", "sim"))
  o$obs[, miss := obsflag]
  o$sim[, miss := simflag]
  update(o, dropout = TRUE)
}

# dropout() for unpaired rows (simulated(paired = FALSE)). In either data set
# the records after dropout may be flagged or absent, so each flag is
# optional. `obs` and `sim` are quosures, NULL when the argument is not given.
.dropoutUnpaired <- function(o, obs, sim) {
  miss <- NULL
  if (is.null(obs) && is.null(sim)) {
    stop(
      "Give at least one of `obs` and `sim`: the flag of the records after ",
      "dropout in the observed or in the simulated data. A data set in which ",
      "the records after dropout are absent needs no flag.",
      call. = FALSE
    )
  }
  o <- .own(o, c("obs", "sim"))
  if (!is.null(obs)) {
    obsflag <- .dropoutFlag(
      rlang::eval_tidy(obs, o$data), "obs", nrow(o$obs), "observed"
    )
    o$obs[, miss := obsflag]
  }
  if (!is.null(sim)) {
    simflag <- .dropoutFlag(
      rlang::eval_tidy(sim, o$simdata), "sim", nrow(o$sim), "simulated"
    )
    o$sim[, miss := simflag]
  }
  o <- update(o, dropout = TRUE)
  # A prediction correction declared before the flags is redone: with
  # unpaired rows the median PRED of a bin is taken over the rows that are
  # not flagged.
  if (isTRUE(o$cor) && identical(o$cortype, "Prediction") && !is.null(o$pred)) {
    o <- .applyPredcorrect(o, pred = o$pred, log = isTRUE(o$cor.log), warn = FALSE)
  }
  o
}

# A dropout flag must be logical, without missing values, with one value per
# row of its data set.
.dropoutFlag <- function(flag, name, n, what) {
  if (!is.logical(flag)) {
    stop(
      sprintf(
        "`%s` must be logical, for example %s = MISS == 1; it is %s.",
        name, name, class(flag)[1]
      ),
      call. = FALSE
    )
  }
  if (anyNA(flag)) {
    stop(
      sprintf(
        "`%s` has missing values (%d): every %s record must be flagged TRUE or FALSE.",
        name, sum(is.na(flag)), what
      ),
      call. = FALSE
    )
  }
  if (length(flag) != n) {
    stop(
      sprintf(
        "`%s` has length %d but the %s data has %d rows.",
        name, length(flag), what, n
      ),
      call. = FALSE
    )
  }
  flag
}

# Dropout flags are declared (dropout()).
.dropoutDeclared <- function(o) {
  isTRUE(o$dropout)
}

# Stops in a part of the package that does not take dropout flags. `what`
# names the part, as the start of a sentence.
.stopIfDropout <- function(o, what) {
  if (.dropoutDeclared(o)) {
    stop(
      what, " cannot be used with dropout flags (dropout()): the flagged ",
      "records would be used as observations.",
      call. = FALSE
    )
  }
  invisible(o)
}
