#' Prediction corrected Visual Predictive Check (pcVPC)
#'
#' Specify prediction variable for pcVPC
#'
#' @details \code{predcorrect()} can be called before or after \code{binning()}.
#'   The correction uses the median \code{pred} of each bin (and stratum),
#'   taken over the records with a non-missing \code{pred}. A record with a
#'   missing \code{pred}, or with \code{pred <= 0} when \code{log = FALSE}, gets
#'   an \code{NA} corrected value, and a warning gives the number of such
#'   records. The LOESS correction in \code{binless()} does the same. This
#'   differs from tidyvpc, which sets the corrected value to 0 when
#'   \code{pred} is 0 and still divides by \code{pred} in its LOESS
#'   correction.
#'
#'   With unpaired rows (\code{simulated(paired = FALSE)}), \code{pred} is
#'   read from the simulated data as well, and every row is corrected with its
#'   own \code{pred}. The median \code{pred} of a bin is taken over the rows
#'   that are present and not flagged as after dropout, see
#'   \code{median.pred}.
#'
#' @title predcorrect
#' @param o tidyvpc object
#' @param pred prediction variable in observed data
#' @param data observed data supplied in \code{observed()} function
#' @param ... Not used; must be empty. An unknown or misspelt named argument is an error.
#' @param log logical indicating whether DV was modeled in logarithimic scale
#' @param median.pred for unpaired rows (\code{simulated(paired = FALSE)})
#'   only: the rows from which the median \code{pred} of a bin is taken.
#'   \code{"simulated"} (the default) takes it from the simulated rows of the
#'   bin and uses it for both data sets, \code{"observed"} takes it from the
#'   observed rows and uses it for both, and \code{"each"} gives each data set
#'   the median of its own rows. With paired rows the argument has no effect:
#'   the simulated rows of a bin then have the \code{pred} of the observed
#'   rows.
#' @return Updates \code{tidyvpcobj} with required information to performing prediction correction which include \code{predcor} logical indicating whether
#'   prediction corrected VPC is to be performed, \code{predcor.log} logical indicating whether the DV is on a log-scale, and the \code{pred} prediction
#'   column from the original data.
#' @references Bergstrand M, Hooker AC, Wallin JE, Karlsson MO (2011).
#'   Prediction-Corrected Visual Predictive Checks for Diagnosing Nonlinear
#'   Mixed-Effects Models. \emph{The AAPS Journal} 13(2):143-151.
#'   \doi{10.1208/s12248-011-9255-z}
#' @examples
#' require(magrittr)
#'
#' obs_data <- obs_data[MDV == 0]
#' sim_data <- sim_data[MDV == 0]
#'
#' # Add PRED variable to observed data from first replicate of
#' # simulated data
#'
#' obs_data$PRED <- sim_data[REP == 1, PRED]
#'
#' vpc <- observed(obs_data, x = TIME, yobs = DV) %>%
#'   simulated(sim_data, ysim = DV) %>%
#'   binning(bin = NTIME) %>%
#'   predcorrect(pred = PRED) %>%
#'   vpcstats()
#'
#' # With binless(), the prediction correction uses a LOESS fit of PRED
#' # (predcorrect() can come before or after binless()).
#' \donttest{
#' vpc <- observed(obs_data, x = TIME, yobs = DV) %>%
#'   simulated(sim_data, ysim = DV) %>%
#'   predcorrect(pred = PRED) %>%
#'   binless() %>%
#'   vpcstats()
#' }
#'
#' @seealso \code{\link{observed}} \code{\link{simulated}} \code{\link{censoring}} \code{\link{stratify}} \code{\link{binning}} \code{\link{binless}} \code{\link{vpcstats}}

#' @export
predcorrect <- function(o, ...) UseMethod("predcorrect")

#' @rdname predcorrect
#' @export
predcorrect.tidyvpcobj <- function(o, pred, data = o$data, log = FALSE,
                                   median.pred = c("simulated", "observed", "each"),
                                   ...) {
  rlang::check_dots_empty()
  ypc <- y <- NULL
  choices <- c("simulated", "observed", "each")
  if (!identical(median.pred, choices) &&
    !(is.character(median.pred) && length(median.pred) == 1 && median.pred %in% choices)) {
    stop(
      "`median.pred` must be one of \"simulated\", \"observed\" or \"each\".",
      call. = FALSE
    )
  }
  median.pred <- median.pred[1]

  predq <- if (!missing(pred)) rlang::enquo(pred)
  if (missing(pred)) {
    pred <- o$pred
  } else {
    pred <- rlang::eval_tidy(rlang::enquo(pred), data)
  }
  if (is.null(pred)) {
    stop("No pred specified")
  }

  # With unpaired rows the simulated rows have a PRED of their own, read from
  # the simulated data.
  if (.unpaired(o)) {
    if (!is.null(predq)) {
      o$.simq$pred <- predq
      o$simpred <- .simSideValue(o, predq, "pred")
    }
    o$median.pred <- median.pred
  }

  o <- .own(o, c("obs", "sim"))
  o <- .applyPredcorrect(o, pred = pred, log = log)

  update(o, cor = TRUE, cor.log = log, cortype = "Prediction", pred = pred)
}

#' No pred correction for Visual Predictive Check (VPC)
#'
#' Optional function to use indicating no pred correction for VPC.
#'
#' @title nopredcorrect
#' @param o tidyvpcobj
#' @param ... Not used; must be empty. An unknown or misspelt named argument is an error.
#' @examples
#' require(magrittr)
#'
#' obs <- obs_data[MDV == 0]
#' sim <- sim_data[MDV == 0]
#' obs$PRED <- sim[REP == 1, PRED]
#'
#' # Prediction correct, then switch the correction off again
#' vpc <- observed(obs, x = TIME, yobs = DV) %>%
#'   simulated(sim, ysim = DV) %>%
#'   predcorrect(pred = PRED) %>%
#'   nopredcorrect() %>%
#'   binning(bin = NTIME) %>%
#'   vpcstats()
#' @export
nopredcorrect <- function(o, ...) UseMethod("nopredcorrect")

#' @rdname nopredcorrect
#' @export
nopredcorrect.tidyvpcobj <- function(o, ...) {
  rlang::check_dots_empty()
  update(o, cor = FALSE)
}

# Compute the prediction corrected values ypc in o$obs and o$sim. The median
# PRED is taken per stratum-and-bin (over the whole data while no binning is
# set, which binning() then redoes) over the non-missing PRED values. A record
# with a missing PRED, or with PRED <= 0 on the normal scale (where the
# correction divides by PRED), gets an NA correction, and one warning gives
# how many unless `warn = FALSE`. predcorrect() always warns, so the
# recomputation once the bins are known (binning()) is quiet: the user has had
# the warning about the same records. The caller must own o$obs and o$sim.
.applyPredcorrect <- function(o, pred, log, warn = TRUE) {
  ypc <- y <- NULL

  if (.unpaired(o)) {
    return(.applyPredcorrectUnpaired(o, pred = pred, log = log, warn = warn))
  }
  stratbin <- o$.stratbin
  mpred <- data.table(stratbin, pred)
  mpred <- mpred[, mpred := median(pred, na.rm = TRUE), by = stratbin]
  mpred <- mpred$mpred

  bad <- is.na(pred)
  nmissing <- sum(bad)
  nnonpos <- 0L
  if (!log) {
    nonpos <- !bad & pred <= 0
    nnonpos <- sum(nonpos)
    bad <- bad | nonpos
  }
  if (warn && any(bad)) {
    what <- c(
      if (nmissing > 0) "a missing PRED",
      if (nnonpos > 0) "PRED <= 0 (not possible on the normal scale)"
    )
    warning(
      sprintf(
        "%d record(s) have %s; their prediction corrected values are NA. The bin median PRED is taken over the other records.",
        sum(bad),
        paste(what, collapse = " or ")
      ),
      call. = FALSE
    )
  }

  if (!log) {
    pred[bad] <- NA
  }
  # A simulated row is corrected with its own PRED and with the median PRED
  # of its own bin.
  simpred <- .simPred(o, pred)
  simmpred <- .simMedianPred(o, mpred)
  if (log) {
    o$obs[, ypc := (mpred - pred) + y]
    o$sim[, ypc := (simmpred - simpred) + y]
  } else {
    o$obs[, ypc := (mpred / pred) * y]
    o$sim[, ypc := (simmpred / simpred) * y]
  }
  o
}

# The prediction correction of an object with unpaired rows
# (simulated(paired = FALSE)). Every row is corrected with its own PRED. The
# median PRED of a bin is taken over the rows that are present and not
# flagged as after dropout: over the simulated rows for both data sets
# (o$median.pred "simulated", the default), over the observed rows for both
# ("observed"), or for each data set over its own rows ("each"). Missing and
# non-positive PRED are handled as with paired rows. The caller must own
# o$obs and o$sim.
.applyPredcorrectUnpaired <- function(o, pred, log, warn = TRUE) {
  ypc <- y <- .p <- NULL
  simpred <- o$simpred
  if (is.null(simpred)) {
    stop("No pred specified for the simulated data", call. = FALSE)
  }
  choice <- if (is.null(o$median.pred)) "simulated" else o$median.pred
  stratbin <- o$.stratbin
  simstratbin <- o$.simstratbin

  # The median PRED of every bin of a data set, and the median of the bin of
  # every row.
  medians <- function(p, keep, sb) {
    d <- data.table(.p = replace(p, !keep, NA))
    if (is.null(sb)) {
      d[, list(.m = median(.p, na.rm = TRUE))]
    } else {
      d[, list(.m = median(.p, na.rm = TRUE)), by = sb]
    }
  }
  lookup <- function(tab, sb, n) {
    if (is.null(sb)) rep(tab$.m, n) else tab[sb, on = names(sb)]$.m
  }
  obsmed <- medians(pred, !.obsMiss(o), stratbin)
  simmed <- medians(simpred, !.simMiss(o), simstratbin)
  mpred <- lookup(if (choice == "simulated") simmed else obsmed, stratbin, nrow(o$obs))
  simmpred <- lookup(if (choice == "observed") obsmed else simmed, simstratbin, nrow(o$sim))

  bad <- is.na(pred)
  simbad <- is.na(simpred)
  nmissing <- sum(bad) + sum(simbad)
  nnonpos <- 0L
  if (!log) {
    nonpos <- !bad & pred <= 0
    simnonpos <- !simbad & simpred <= 0
    nnonpos <- sum(nonpos) + sum(simnonpos)
    bad <- bad | nonpos
    simbad <- simbad | simnonpos
  }
  if (warn && (any(bad) || any(simbad))) {
    what <- c(
      if (nmissing > 0) "a missing PRED",
      if (nnonpos > 0) "PRED <= 0 (not possible on the normal scale)"
    )
    warning(
      sprintf(
        "%d observed and %d simulated record(s) have %s; their prediction corrected values are NA. The bin median PRED is taken over the other records.",
        sum(bad), sum(simbad),
        paste(what, collapse = " or ")
      ),
      call. = FALSE
    )
  }
  if (!log) {
    pred[bad] <- NA
    simpred[simbad] <- NA
  }
  if (log) {
    o$obs[, ypc := (mpred - pred) + y]
    o$sim[, ypc := (simmpred - simpred) + y]
  } else {
    o$obs[, ypc := (mpred / pred) * y]
    o$sim[, ypc := (simmpred / simpred) * y]
  }
  o
}
