#' Perform binless Visual Predictive Check (VPC)
#'
#' Use this function in substitute of traditional binning methods to derive VPC. For continuous
#' VPC, this is obtained using additive quantile regression (\code{quantreg::rqss()}) and loess for pcVPC. While for categorical,
#' VPC, this is obtained using a generalized additive model(\code{gam(family = "binomial")}).
#'
#' @title binless
#' @param o tidyvpc object
#' @param optimize logical indicating whether smoothing parameters should be optimized (for a continuous VPC by the SIC of the
#'   fitted curve, see Details).
#'   With \code{optimize = FALSE} no \code{lambda} is searched for, and the
#'   LOESS \code{span} of a prediction corrected VPC only when it is not
#'   given. A \code{lambda} that is given is used as it is. The smoothing of
#'   the proportion below the LLOQ (\code{pctblq}) is chosen by marginal
#'   likelihood with either setting (see Details).
#' @param optimization.interval For a continuous VPC, the interval of
#'   log-lambda searched, \code{c(lower, upper)} (finite, lower < upper), in
#'   the units of x as \code{lambda} is (see \code{lambda}). By default
#'   (\code{NULL}) it is \code{log(r) + c(-3, 4)}, r the range of x of the
#'   curve (in each stratum): the same search in any unit of x. A warning
#'   names each percentile (and stratum) whose log-lambda is at an end of the
#'   search (see Details). For a categorical VPC, the interval searched for
#'   \code{sp} (by default \code{c(0, 7)}). Only applicable if
#'   \code{optimize = TRUE}.
#' @param loess.ypc Deprecated; it will be removed in a future version, and
#'   supplying it gives a warning. A prediction correction
#'   (\code{predcorrect()}, before or after \code{binless()}) always uses the
#'   LOESS correction in a binless VPC, so this argument is not needed.
#' @param lambda numeric vector of length 3 specifying log-lambda values for each quantile. If stratified,
#'   either one such vector for every stratum, or a \code{data.frame} with one
#'   row per quantile and one column per stratum. A column is named as the
#'   stratum: its levels joined by \code{"."} as in
#'   \code{names(o$strat.split)} (\code{"F"}, or \code{"F.Study A"} for two
#'   stratification variables), or with each level prefixed by its variable
#'   and \code{"_"} (\code{"GENDER_F"}, \code{"GENDER_F.STUDY_Study A"}).
#'   Where two strata would get the same joined name (\code{A = 1, B = 5.5}
#'   and \code{A = 1.5, B = 5} both join to \code{"1.5.5"}), only the
#'   prefixed names are accepted, and \code{names(o$strat.split)} are the
#'   prefixed names.
#'   Columns are matched to strata by name, and every stratum needs one.
#'   See below examples. Only applicable to continuous VPC. Log-lambda is in
#'   the units of x, as \code{llam.qpred} of the result reports the values
#'   chosen: lambda multiplies the changes of slope of the curve, so the same
#'   smoothing has a log-lambda larger by \code{log(60)} with x in minutes
#'   than in hours.
#' @param span numeric between 0,1 specifying smoothing parameter for loess prediction corrected; if stratified,
#'   one value for every stratum or one per stratum in the order of
#'   \code{names(o$strat.split)}. Only applicable for a prediction corrected
#'   continuous VPC, and then \code{predcorrect()} must come before
#'   \code{binless()}: \code{binless(span = )} on a VPC without prediction
#'   correction is an error. Without \code{span}, \code{predcorrect()} can come
#'   before or after \code{binless()}.
#' @param sp list of smoothing parameters applied to \code{mgcv::gam()}. Elements of list must be in the same order as unique values of DV. If one or more stratification variables present,
#' the order of sp should be specified as unique combination of strata + DV, in ascending order. See below examples. Only applicable for categorical VPC with \code{optimize = FALSE}.
#' @param ... Not used; must be empty. An unknown or misspelt named argument is an error.
#' @return For continuous VPC, updates \code{tidyvpcobj} with additive quantile regression fits for observed and simulated data for the quantiles specified in the \code{qpred} argument of
#'   \code{vpcstats()}.
#'   If \code{optimize = TRUE} argument is specified, the resulting \code{tidyvpcobj} will contain optimized lambda values according to the SIC.  For prediction
#'   corrected VPC (pcVPC), it will contain the span used for LOESS smoothing (optimized if not given). For categorical VPC,
#'   updates \code{tidyvpcobj} with fits obtained by \code{gam(family="binomial")} for observed and simulated data for each category of DV (in each stratum if \code{stratify} defined).
#'   If \code{optimize = TRUE} argument is specified, the resulting \code{tidyvpcobj} wil contain optimized \code{sp} values according to AIC.
#'
#' @details
#' Each percentile curve of a continuous VPC is the quantile smoothing spline
#' of \code{quantreg::rqss()}, the solution of a linear programme. The
#' interior-point solver of \code{rqss()} can stop early (quantreg's warning
#' "tiny diagonals replaced with Inf when calling blkfct"), and even when it
#' converges it stops near the solution rather than at it. \code{binless()}
#' takes its result to the exact solution and checks that it is optimal
#' (falling back on the simplex method, \code{quantreg::rq.fit.br()}), so
#' the curves, and the criterion below, are those of the exact solution.
#'
#' The smoothing parameter of each percentile curve, log-lambda, is chosen by
#' minimising the Schwarz information criterion (SIC) of the fitted curve,
#' \eqn{2 n \log(F / n) + \mathrm{edf} \log(n)} up to a constant, over
#' \code{optimization.interval} (that of \code{AIC(rqss(...), k = -1)} in
#' quantreg, for the exact solution; not the AIC). n is the number of
#' records, F the fidelity (the sum of the check loss of the residuals) and
#' edf the effective dimension of the fit: its number of kinks + 2 (Koenker,
#' Ng and Portnoy 1994). quantreg counts the records within 1e-5 of the curve
#' instead, the same number on data in general position, but one that
#' depends on the unit of the DV and counts every record of a tied value the
#' curve passes through (such as BLQ records stored as 0).
#'
#' A fit with an edf above n / 2 is not chosen. As a curve passes through
#' more of the records its fidelity, and the SIC with it, falls towards
#' minus infinity, so over a wide enough interval the SIC would choose a
#' curve close to the data themselves. For the median of pure noise
#' (simulated) the SIC falls with every further interpolated record from
#' about n (1 - 2 / log(n)) on, which is n / 2 at n = 55 and more for more
#' records; for the outer percentiles it falls sooner, and with up to a few
#' hundred records it favours a bending curve over the straight line even
#' for pure noise: check those curves, or give \code{lambda}. When no
#' log-lambda in the interval gives a fit with an edf of n / 2 or less, it is
#' an error.
#'
#' The SIC is a step function of log-lambda (the fit is the same over a range
#' of lambda), on which a local search stops at different points on
#' different machines. \code{binless()} evaluates it on a grid of step 0.05
#' over the interval, from the upper end (the smoothest fit) down to the
#' first fit with an edf above n / 2, and takes the smallest log-lambda at
#' the minimum, the start of its step (a step narrower than the grid can be
#' missed). A warning names each percentile (and stratum) whose log-lambda
#' is at an end of the interval, where the SIC may be smaller beyond it, or
#' at the least smoothing allowed, where the curve is the least smooth
#' \code{binless()} would choose. There is no warning at the upper end when
#' the fit there is the straight line, nor at the lower end when it is the
#' closest to the data that any curve can be: lambdas beyond give the same
#' fit.
#'
#' The default interval, \code{log(r) + c(-3, 4)} (r the range of x), is
#' about the old \code{c(0, 7)} for x in hours over a day, so on such data
#' the curves are close to those of pmxvpc 1.1. The SIC can be lower still
#' below it, above all for the outer percentiles: on the bundled data the
#' SIC of the 95th percentile is lowest at log-lambda -4.1 (the interval
#' starts at -0.25), for a curve of edf 75 that bends with the noise, so
#' the default VPC warns that q0.95 is at the lower end. In 15 simulated and
#' bundled data sets, more than half of the 5th and 95th percentiles did, and
#' two of the 15 medians. The warning means that the
#' criterion would choose a more flexible curve than the interval allows.
#' Look at that curve: if it follows the data, keep it (give \code{lambda} to
#' fix it without the warning); to let the SIC choose, widen the interval
#' (e.g. \code{optimization.interval = log(r) + c(-10, 4)}, with r in the
#' units of x), and judge whether the curve it gives follows the data or the
#' noise. How the outer percentiles are smoothed is to be revisited in a
#' later version.
#'
#' The LOESS span of a prediction corrected VPC is chosen by a grid search
#' too (AICc, grid step 0.01 over 0.1 to 0.9). Both are chosen on the
#' observed data and applied unchanged to
#' every simulated replicate, as in step 3 of the procedure of Jamsen et al.
#' (2018): the simulated curves are fitted with the smoothing of the observed
#' curve, not each with its own.
#'
#' The method is that of Jamsen et al. (2018). pmxvpc differs where there is
#' censoring: censored values are not imputed. With a prediction correction
#' they are left out of the fits; without one, the observed values (the LLOQ
#' itself, or the placeholder in the data) are fitted and the percentiles at or
#' below the LLOQ are not reported. The percentage below the LLOQ is a smoothed
#' local percentage over x (a binomial GAM), not a cumulative one.
#'
#' A prediction correction uses a LOESS fit of PRED over x in place of the bin
#' median PRED: \code{l.ypc = y * lpred / pred} (\code{y + lpred - pred} on the
#' log scale). On the normal scale a record with \code{pred <= 0} gets an
#' \code{NA} corrected value, and a warning gives the number of such records.
#' With censoring, the censored observed and simulated values are left out of
#' the fits of a prediction corrected VPC (see \code{\link{censoring}}). Each
#' fitted curve, observed or simulated, then runs from the first to the last
#' x of the values it was fitted to; before and after, it has no data and is
#' \code{NA}. The simulated median and interval at an x are taken over the
#' replicates whose curve reaches that x, and are \code{NA} where fewer than
#' 20 replicates do (all replicates, when there are fewer than 20), the number
#' PsN requires for an interval. Near the ends of a curve these replicates are
#' a selection: those whose values stay above the LLOQ longest, which tend to
#' be the replicates with high values. The interval there is that of this
#' selection, not of a typical replicate, and lies higher.
#'
#' The span is searched only among spans for which the AICc is defined (the
#' LOESS fit uses fewer than n - 2 degrees of freedom, n the number of PRED
#' values of the stratum; beyond that the fit interpolates PRED and the
#' correction would be none). A stratum with too few records or distinct x
#' for any span is an error that names it. A \code{span} that is given is used
#' as it is; where it cannot be fitted that is an error naming the stratum, and
#' where it makes the fit interpolate PRED a warning says that the correction
#' there is (nearly) none.
#'
#' Without a prediction correction, \code{binless()} has no rule for the ULOQ
#' (it has one for the LLOQ): the values above a declared ULOQ are fitted as
#' they are, and a warning says so. With a prediction correction they are
#' left out of the fits, as are the values below the LLOQ.
#'
#' With prediction correction and censoring, a curve may rest on very few
#' values: where only one or two uncensored observations remain, typically
#' at the high end of x, the percentile curve (the observed one above all)
#' continues straight through them and can fall outside the data, even below
#' all of it or below zero (which has no value on a log axis). There is no
#' cut-off rule: the number of uncensored records at each x is not shown by
#' the plot, so read the ends of the curves with the data in view.
#'
#' With censoring, \code{pctblq} holds the percentage of values below the LLOQ
#' as a smooth function of x, in \% (0 to 100): at every x, the observed
#' percentage (\code{y}) and the median and the interval of the same curve
#' over the replicates (\code{md}, \code{lo}, \code{hi}), as
#' \code{binning()} reports it per bin. Each curve, the observed one and that
#' of every replicate, is a binomial GAM (\code{mgcv::gam()}) of the BLQ
#' indicator on x, with a cubic regression spline of up to 10 knots whose
#' smoothing parameter is chosen by marginal likelihood (\code{method =
#' "ML"}) for that curve, also with
#' \code{optimize = FALSE}. The observed and the simulated curves are made
#' the same way so that, when the model is right, the observed curve behaves
#' like one more replicate. A simulated value is BLQ when it
#' is below the LLOQ of its observation row. A binless VPC has no
#' \code{pctalq}.
#'
#' A reference correction (\code{refcorrect()}, \code{refcorrectCFB()}) cannot
#' be used with \code{binless()}, which is an error.
#'
#' x and the DV must be finite (not \code{NA} or \code{Inf}), and x must take at least three distinct
#' values (in every stratum); with a prediction correction and censoring, among
#' the uncensored observed values, as those are the ones fitted.

#' @references Jamsen KM, Patel K, Nieforth K, Kirkpatrick CMJ (2018). A
#'   regression approach to visual predictive checks for population
#'   pharmacometric models. \emph{CPT: Pharmacometrics & Systems Pharmacology}
#'   7(10):678-686. \doi{10.1002/psp4.12319}
#'
#'   Koenker R, Ng P, Portnoy S (1994). Quantile smoothing splines.
#'   \emph{Biometrika} 81(4):673-680. \doi{10.1093/biomet/81.4.673}
#' @seealso \code{\link{observed}} \code{\link{simulated}} \code{\link{censoring}} \code{\link{predcorrect}} \code{\link{stratify}} \code{\link{binning}} \code{\link{vpcstats}}
#' @examples
#' \donttest{
#'
#' require(magrittr)
#' require(data.table)
#'
#' obs_data <- obs_data[MDV == 0]
#' sim_data <- sim_data[MDV == 0]
#'
#'
#' vpc <- observed(obs_data, yobs = DV, x = TIME) %>%
#'   simulated(sim_data, ysim = DV) %>%
#'   binless() %>%
#'   vpcstats()
#'
#' # Binless example with LOESS prediction correction: predcorrect() before
#' # or after binless() switches it on.
#' obs_data$PRED <- sim_data[REP == 1, PRED]
#'
#' vpc <- observed(obs_data, yobs = DV, x = TIME) %>%
#'   simulated(sim_data, ysim = DV) %>%
#'   predcorrect(pred = PRED) %>%
#'   binless() %>%
#'   vpcstats()
#'
#' # Binless example with user specified lambda values stratified on
#' # "GENDER" with 2 levels ("M", "F"), 10%, 50%, 90% quantiles.
#'
#' lambda_strat <- data.table(
#'   GENDER_M = c(3, 5, 2),
#'   GENDER_F = c(1, 3, 4)
#' )
#'
#' vpc <- observed(obs_data, yobs = DV, x = TIME) %>%
#'   simulated(sim_data, ysim = DV) %>%
#'   stratify(~GENDER) %>%
#'   binless(optimize = FALSE, lambda = lambda_strat) %>%
#'   vpcstats(qpred = c(0.1, 0.5, 0.9))
#'
#' # Binless example for categorical DV with optimized smoothing
#' vpc <- observed(obs_cat_data, x = agemonths, yobs = zlencat) %>%
#'   simulated(sim_cat_data, ysim = DV) %>%
#'   stratify(~Country_ID_code) %>%
#'   binless() %>%
#'   vpcstats(vpc.type = "cat", quantile.type = 6)
#'
#' # Binless example for categorical DV with user specified sp values
#' user_sp <- list(
#'   Country1_prob0 = 100,
#'   Country1_prob1 = 3,
#'   Country1_prob2 = 4,
#'   Country2_prob0 = 90,
#'   Country2_prob1 = 3,
#'   Country2_prob2 = 4,
#'   Country3_prob0 = 55,
#'   Country3_prob1 = 3,
#'   Country3_prob2 = 200
#' )
#'
#' vpc <- observed(obs_cat_data, x = agemonths, yobs = zlencat) %>%
#'   simulated(sim_cat_data, ysim = DV) %>%
#'   stratify(~Country_ID_code) %>%
#'   binless(optimize = FALSE, sp = user_sp) %>%
#'   vpcstats(vpc.type = "categorical", conf.level = 0.9, quantile.type = 6)
#' }
#'
#' @export
binless <- function(o, ...) UseMethod("binless")

#' @rdname binless
#' @export
binless.tidyvpcobj <- function(o,
                               optimize = TRUE,
                               optimization.interval = NULL,
                               loess.ypc = FALSE,
                               lambda = NULL,
                               span = NULL,
                               sp = NULL,
                               ...) {
  rlang::check_dots_empty()
  if (!missing(loess.ypc)) {
    warning(
      "`loess.ypc` is deprecated and will be removed in a future version: ",
      "a prediction correction (predcorrect(), before or after binless()) ",
      "always uses the LOESS correction.",
      call. = FALSE
    )
  }
  if (class(o) != "tidyvpcobj") {
    stop(
      "No tidyvpcobj found, observed(...) %>% simulated(...) must be called prior to binless()"
    )
  }

  if (!is.null(optimization.interval) && (
    !is.numeric(optimization.interval) || length(optimization.interval) != 2 ||
      !all(is.finite(optimization.interval)) ||
      optimization.interval[1] >= optimization.interval[2])) {
    stop(
      "`optimization.interval` must be two finite numbers, c(lower, upper), with lower < upper.",
      call. = FALSE
    )
  }
  if (!is.null(lambda)) {
    lambda.values <- unlist(lambda, use.names = FALSE)
    if (!is.numeric(lambda.values) || !all(is.finite(lambda.values))) {
      stop("`lambda` must be finite numbers (no NA, NaN or Inf).", call. = FALSE)
    }
  }
  if (!is.null(span)) {
    span.values <- unlist(span, use.names = FALSE)
    if (!is.numeric(span.values) || anyNA(span.values) ||
      any(span.values <= 0 | span.values > 1)) {
      stop("`span` must be a number between 0 and 1 (larger than 0).", call. = FALSE)
    }
  }

  if (!optimize) {
    if (is.null(lambda) && is.null(sp)) {
      stop("Set optimize = TRUE if no lambda or sp arguments specified")
    }
  }

  if (!is.null(sp)) {
    if (optimize) {
      optimize <- FALSE
    }
    sp <- lapply(sp, function(x) x <- c(sp = x))
  }

  .checkBinlessData(o)
  .checkBinlessCorrection(o)

  if (loess.ypc && is.null(o$cor)) {
    stop(
      "Use predcorrect() before binless() in order to use LOESS prediction corrected"
    )
  }

  if (!is.null(span) && !loess.ypc && !.isPredCorrected(o)) {
    stop(
      "`span` is the LOESS smoothing parameter of a prediction corrected VPC: use predcorrect() before binless()."
    )
  }

  # if binless categorical, check that sp length = number of unique categories of y

  method <- list(
    method = "binless",
    optimize = optimize,
    optimization.interval = optimization.interval,
    loess.ypc = loess.ypc,
    lambda = lambda,
    span = span,
    sp = sp
  )

  update(o, vpc.method = method)
}
