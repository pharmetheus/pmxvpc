#' Censoring observed data for Visual Predictive Check (VPC)
#'
#' Specify censoring variables or censoring value for VPC using this function.
#' Censoring is for values below or above a limit of quantification. The
#' records after the dropout of a subject are not declared here, but with
#' \code{\link{dropout}}.
#'
#' @title censoring
#' @param o tidyvpc object
#' @param blq logical variable, evaluated in the observed data, flagging the
#'   observed records below the limit of quantification, e.g. \code{blq = DV <
#'   10} or \code{blq = DV < LLOQ}. A flag column such as \code{blq = CENS ==
#'   1} works as well. When \code{blq} is not given but \code{lloq} is, the
#'   observed records with \code{DV < lloq} are flagged (PsN's rule).
#' @param lloq the lower limit of quantification: a number (e.g. \code{lloq =
#'   10}) or a column of the observed data (e.g. \code{lloq = LLOQ}), which
#'   allows a limit that varies, for example by study. With unpaired rows
#'   (\code{simulated(paired = FALSE)}) a number is used for both data sets,
#'   and a column must be in the simulated data as well: a simulated value is
#'   censored against the limit of its own row. The same holds for
#'   \code{uloq}.
#' @param alq logical variable indicating above limit of quantification. When
#'   \code{alq} is not given but \code{uloq} is, the observed records with
#'   \code{DV > uloq} are flagged.
#' @param uloq number or numeric variable in data indicating the upper limit of
#'   quantification
#' @param data observed data supplied in \code{observed()} function
#' @param ... Not used; must be empty. An unknown or misspelt named argument is an error.
#' @details Censoring can be declared here or through the same arguments of
#'   \code{\link{observed}}; the two are equivalent. The flags \code{blq} and
#'   \code{alq} apply to the observed records. Declaring a finite \code{lloq}
#'   (\code{uloq}) switches censoring on, whether or not an observed record
#'   is below it (PsN does the same with \code{-lloq}/\code{-uloq}): the
#'   simulated values below it are censored, the percentiles at or below it are
#'   not reported, and \code{pctblq} (\code{pctalq}) is returned. A simulated value is censored
#'   by its own value: below the \code{lloq} (above the \code{uloq}) of its
#'   observation row. The simulated data therefore need no flag or limit
#'   column of their own.
#'
#'   In \code{\link{vpcstats}}, the percentage of censored values per bin
#'   (\code{pctblq}, \code{pctalq}) is computed from every record. In a
#'   \code{binless()} VPC, \code{pctblq} is the percentage below the LLOQ as
#'   a smooth function of x (see \code{\link{binless}}), and there is no
#'   \code{pctalq}. The
#'   percentiles follow the rules of PsN:
#'   \itemize{
#'   \item Without prediction correction, a censored observed value takes
#'   part in a binned percentile as below (above) every other value, and every
#'   reported percentile, observed or simulated, at or below the LLOQ (at or
#'   above the ULOQ) is \code{NA}. When the limit varies within a bin, the strictest one
#'   applies: the highest LLOQ and the lowest ULOQ. \code{binless()} applies
#'   the LLOQ rule at each x, with the highest LLOQ of the records at that x
#'   (it has no ULOQ rule: without \code{predcorrect()} it warns that a
#'   declared ULOQ is ignored, and fits the values above it as they are).
#'   \item With \code{\link{predcorrect}}, the censored observed and
#'   simulated values are left out before the percentiles are computed (in a
#'   \code{binless()} VPC, before the percentile curves are fitted). A bin
#'   with every observed or every simulated value censored is kept, with
#'   \code{NA} statistics and a warning. In a \code{binless()} VPC, where
#'   only one or two uncensored observations remain at an x, the percentile
#'   curve rests on them and can fall outside the data; see
#'   \code{\link{binless}}.
#'   }
#'
#'   \code{binless()} fits its observed percentiles to the observed values as
#'   they are, so they depend on the value stored in DV for the censored
#'   records (for example 0 or the LLOQ) near the limit. Censored quantile
#'   regression, which would not, is not implemented.
#' @return Updates \code{obs} \code{data.frame} in \code{tidypcobj} with
#'   censored values for observed data which includes \code{lloq} and
#'   \code{uloq} specified values for lower/upper limit of quantification.
#'   Logicals for \code{blq} and \code{alq} are returned which indicate whether
#'   the DV value lies below/above limit of quantification.
#' @examples
#' require(magrittr)
#'
#' vpc <- observed(obs_data, x = TIME, yobs = DV) %>%
#'   simulated(sim_data, ysim = DV) %>%
#'   censoring(blq = (DV < 50), lloq = 50) %>%
#'   binning(bin = "pam", nbins = 5) %>%
#'   vpcstats()
#'
#' # Using LLOQ variable in data with different values of LLOQ by Study:
#'
#' # The limit is taken from the observed data; each simulated value is
#' # censored against the limit of its own observation.
#' obs_data$LLOQ <- obs_data[, ifelse(STUDY == "Study A", 50, 25)]
#'
#' vpc <- observed(obs_data, x = TIME, yobs = DV) %>%
#'   simulated(sim_data, ysim = DV) %>%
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
  rlang::check_dots_empty()
  # A flag that was not given, and was derived from its limit earlier, is
  # derived again, from the new limit.
  deriveBlq <- missing(blq) && (is.null(o$obs$blq) || isTRUE(o$blq.derived))
  deriveAlq <- missing(alq) && (is.null(o$obs$alq) || isTRUE(o$alq.derived))
  # The expressions of the limits are kept: with unpaired rows
  # (simulated(paired = FALSE)) they are evaluated in the simulated data too.
  simq <- o$.simq
  if (!missing(lloq)) {
    simq$lloq <- rlang::enquo(lloq)
  }
  if (!missing(uloq)) {
    simq$uloq <- rlang::enquo(uloq)
  }
  blq <- if (missing(blq)) o$obs$blq else rlang::eval_tidy(rlang::enquo(blq), data)
  lloq <- if (missing(lloq)) o$obs$lloq else rlang::eval_tidy(rlang::enquo(lloq), data)
  alq <- if (missing(alq)) o$obs$alq else rlang::eval_tidy(rlang::enquo(alq), data)
  uloq <- if (missing(uloq)) o$obs$uloq else rlang::eval_tidy(rlang::enquo(uloq), data)

  # Without a flag, an observed value is censored when it is below the LLOQ
  # (above the ULOQ), as in PsN.
  if (deriveBlq) {
    blq <- if (is.numeric(lloq) && any(is.finite(lloq))) {
      (o$obs$y < lloq) %in% TRUE
    }
  }
  if (deriveAlq) {
    alq <- if (is.numeric(uloq) && any(is.finite(uloq))) {
      (o$obs$y > uloq) %in% TRUE
    }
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

  o <- update(
    o,
    censoring = TRUE, blq.derived = deriveBlq, alq.derived = deriveAlq, .simq = simq
  )
  if (.unpaired(o)) {
    o <- .simSide(o)
  }
  o
}

# Censoring flags for vpcstats(), one per row. The observed flags are those
# declared in censoring() or observed(). Each simulated value is censored by
# its own value against the limit of its own row (.simLimits(): with paired
# rows, the limit of its observation row); a missing simulated value gets a
# missing flag.
.censorFlags <- function(o) {
  obs <- o$obs
  sim <- o$sim
  nobs <- nrow(obs)
  col <- function(x, default) {
    if (is.null(x)) rep(default, nobs) else rep(x, length.out = nobs)
  }
  simlim <- .simLimits(o)
  list(
    obs.blq = col(obs$blq, FALSE),
    obs.alq = col(obs$alq, FALSE),
    obs.lloq = col(obs$lloq, -Inf),
    obs.uloq = col(obs$uloq, Inf),
    sim.blq = sim$y < simlim$lloq & !is.na(simlim$lloq),
    sim.alq = sim$y > simlim$uloq & !is.na(simlim$uloq)
  )
}

# Warn about the bins whose observed or simulated values are all censored:
# with correction they are removed, so the bin's statistics are NA. The
# records after dropout (obsMiss, simMiss) are not looked at: a bin is
# reported when it has records that are not after dropout and all of them
# are censored.
.censoredBinsWarning <- function(obsCens, simCens, stratbin, stratbinrepl,
                                 obsMiss = FALSE, simMiss = FALSE) {
  .cens <- .miss <- NULL
  if (!any(obsCens & !obsMiss) && !any(simCens & !simMiss)) {
    return(invisible())
  }
  allcens <- function(cens, miss) {
    any(!miss) && all(cens[!miss])
  }
  binvars <- names(stratbin)
  allobs <- data.table(.cens = obsCens, .miss = obsMiss)[,
    list(.allcens = allcens(.cens, .miss)),
    by = stratbin
  ]
  allsim <- data.table(.cens = simCens, .miss = simMiss)[,
    list(.allcens = allcens(.cens, .miss)),
    by = stratbinrepl[, binvars, with = FALSE]
  ]
  nobs <- sum(allobs$.allcens)
  nsim <- sum(allsim$.allcens)
  if (nobs > 0 || nsim > 0) {
    warning(
      "Every observed value is censored in ", nobs, " bin(s) and every ",
      "simulated value in ", nsim, " bin(s). With prediction correction ",
      "censored values are removed, so the statistics there are NA.",
      call. = FALSE
    )
  }
  invisible()
}

# Set every reported percentile at or below the LLOQ, or at or above the
# ULOQ, to NA (PsN's rule for censoring without prediction correction).
# lloq and uloq hold one limit per row of stats.
.blankCensored <- function(stats, lloq = -Inf, uloq = Inf) {
  for (col in intersect(c("y", "lo", "md", "hi"), names(stats))) {
    v <- stats[[col]]
    set(stats, j = col, value = replace(v, (v <= lloq | v >= uloq) %in% TRUE, NA))
  }
  stats
}
