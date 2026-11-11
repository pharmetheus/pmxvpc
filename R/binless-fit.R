.binlessvpcstats <- function(o,
                             qpred = c(0.05, 0.5, 0.95),
                             conf.level = 0.9,
                             quantile.type = 7,
                             vpc.type,
                             ...) {
  y <- x <- blq <- fit <- lloq <- NULL

  obs.fits <- o$rqss.obs.fits
  sim.fits <- o$rqss.sim.fits
  obs <- o$obs
  sim <- o$sim
  cor <- o$cor
  xbinless <- o$obs$x

  if (!is.null(o$strat)) {
    x.binless <- c("x", "qname", names(o$strat))
  } else {
    x.binless <- c("x", "qname")
  }

  qpred <- o$qpred
  conf.level <- o$conf.level
  qconf <- c(0, 0.5, 1) + c(1, 0, -1) * (1 - conf.level) / 2

  # Without correction, an observed percentile below the LLOQ is not
  # reported. With correction the censored values were left out of the fits
  # instead (.applyLoessCorrection()), and the corrected scale is not the
  # scale of the LLOQ.
  maskObs <- !isTRUE(cor) && .lloqDeclared(obs)
  if (maskObs) {
    # obs.fits holds, per percentile, one fitted point per observation in
    # the order of the strata (.binlessGroups()); each point gets the LLOQ
    # of its own observation (PC4).
    ord <- unlist(.binlessGroups(o), use.names = FALSE)
    stopifnot(identical(obs.fits$x, rep(obs$x[ord], length(qpred))))
    obs.fits[, lloq := rep(obs$lloq[ord], length(qpred))]
    obs.fits[, blq := ifelse(fit < lloq, TRUE, FALSE)]
  }

  # One curve value per x (and stratum): the median of the fits of its
  # records. Where the LLOQ varies within an x, the strictest one applies, the
  # highest, as in a binned VPC (not the median of the limits).
  obs.fits <- setnames(
    obs.fits[,
      c(
        list(fit = median(fit, na.rm = TRUE)),
        if (maskObs) list(lloq = max(lloq, na.rm = TRUE))
      ),
      by = x.binless
    ],
    "fit",
    "y"
  )
  sim.fits <- setnames(
    sim.fits,
    c("fit", "fit.lb", "fit.ub"),
    c("md", "lo", "hi")
  )

  if (maskObs) {
    obs.fits[, blq := ifelse(y < lloq, TRUE, FALSE)]
    obs.fits[, y := ifelse(blq == TRUE, NA, y)]
  }

  if (!is.null(o$strat)) {
    stats <- obs.fits[sim.fits, on = c("x", "qname", names(o$strat))]
  } else {
    stats <- obs.fits[sim.fits, on = c("x", "qname")]
  }

  # Without correction, no percentile at or below the LLOQ is reported
  # (PsN's rule; binless has no ULOQ).
  if (!isTRUE(cor) && !is.null(stats$lloq)) {
    stats <- .blankCensored(stats, lloq = stats$lloq)
  }

  # The proportion below the LLOQ, observed and simulated, at every x.
  pctblq <- NULL
  if (.lloqDeclared(obs) || (!is.null(obs$blq) && any(obs$blq))) {
    fl <- .censorFlags(obs, sim)
    pctblq <- .binlessPctBlq(o, fl$obs.blq, fl$sim.blq, qconf)
  }

  # Exponentiate DV related variables if lnDV = TRUE
  if (isTRUE(o$lnDV)) {
    stats <- stats[, y := exp(y)]
    stats <- stats[, lo := exp(lo)]
    stats <- stats[, md := exp(md)]
    stats <- stats[, hi := exp(hi)]
  }

  update(o, stats = stats, pctblq = pctblq, vpc.type = vpc.type)
}


# Prepares a continuous binless VPC for binlessfit(): checks the data, applies
# the LOESS prediction correction (l.ypc in o$obs and o$sim) and, when
# optimize = TRUE and no lambda is given, searches log-lambda per percentile
# (and stratum) over `interval` (NULL: the default relative to the range of
# x, .llamInterval()). Smoothing parameters that are given are used as they
# are; no search runs whose result would be discarded.
binlessaugment <- function(o,
                           qpred = c(0.05, 0.50, 0.95),
                           interval = NULL,
                           loess.ypc = FALSE,
                           ...) {
  l.ypc <- NULL
  method <- o$vpc.method

  .checkBinlessData(o)
  .checkBinlessCorrection(o)
  # A prediction correction, declared before or after binless(), is applied
  # with the LOESS fit of PRED: binless has no bins for the median PRED.
  loess.ypc <- isTRUE(loess.ypc) || .isPredCorrected(o)
  # Without prediction correction binless() has no ULOQ rule (as it has for
  # the LLOQ): the values above a declared ULOQ are fitted as they are.
  if (!loess.ypc && any(is.finite(o$obs$uloq))) {
    warning(
      "binless() ignores the ULOQ without prediction correction: values above it are fitted as they are.",
      call. = FALSE
    )
  }

  qpred <- sort(qpred)
  qnames <- paste0("q", qpred)
  obs <- o$obs
  groups <- .binlessGroups(o)

  span <- NULL
  if (loess.ypc) {
    if (is.null(o$pred)) {
      stop(
        "Use predcorrect() before or after binless() for a LOESS prediction corrected VPC.",
        call. = FALSE
      )
    }
    span <- .binlessSpan(method$span, groups, obs$x, o$pred)
    o <- .applyLoessCorrection(o, groups, span)
    obs <- o$obs
    .checkUncensoredX(obs$x, obs$l.ypc, groups)
    if (is.null(o$strat)) {
      span <- span[[1]]
    }
  }

  llam.qpred <- NULL
  if (!isFALSE(method$optimize) && is.null(method$lambda)) {
    resp <- if (loess.ypc) obs$l.ypc else obs$y
    .checkVaryingDV(resp, groups)
    ends <- character()
    kinds <- character()
    llam <- lapply(stats::setNames(seq_along(qpred), qnames), function(q) {
      lapply(seq_along(groups), function(g) {
        i <- groups[[g]]
        x <- obs$x[i]
        y <- resp[i]
        lab <- .llamLabel(qnames[q], names(groups)[g])
        iv <- .llamInterval(interval, x[!is.na(y)])
        s <- .searchLlam(function(llam) .llamCriterion(llam, qpred[q], x, y), iv)
        if (is.na(s$llam)) {
          stop(
            sprintf(
              paste0(
                "No log-lambda in the search interval (%.3g, %.3g) gives a usable fit of %s: ",
                "each fit has an edf (number of kinks + 2) above half the number of records (%d), ",
                "or passes through every record. ",
                "Give `lambda` (with optimize = FALSE)."
              ),
              iv[1], iv[2], lab, sum(!is.na(y))
            ),
            call. = FALSE
          )
        }
        end <- .llamEnd(s, qpred[q], x, y)
        if (!is.na(end)) {
          kinds <<- c(kinds, end)
          ends <<- c(ends, if (end == "usable") {
            sprintf("%s at the least smoothing allowed (log-lambda %.3g)", lab, s$llam)
          } else {
            sprintf("%s at the %s end of (%.3g, %.3g)", lab, end, iv[1], iv[2])
          })
        }
        s$llam
      })
    })
    if (length(ends) > 0) {
      warning(
        paste0(
          "The SIC is smallest at an end of the search for log-lambda: ",
          paste(ends, collapse = "; "), ".",
          if (any(kinds != "usable")) {
            paste0(
              " Beyond an end of the interval the SIC may be smaller: widen ",
              "`optimization.interval`, or give `lambda` (with optimize = FALSE)."
            )
          },
          if (any(kinds == "usable")) {
            paste0(
              " With less smoothing than the least allowed the fits have an edf ",
              "(kinks + 2) above half the number of records, which binless() does ",
              "not choose: check that curve, or give `lambda` (with optimize = FALSE)."
            )
          }
        ),
        call. = FALSE
      )
    }
    llam <- lapply(llam, function(l) stats::setNames(l, names(groups)))
    if (is.null(o$strat)) {
      llam.qpred <- vapply(llam, function(l) l[[1]], numeric(1))
    } else {
      llam.qpred <- llam
    }
  }

  update(
    o,
    llam.qpred = llam.qpred,
    span = span,
    qpred = qpred,
    loess.ypc = loess.ypc
  )
}

binlessfit <- function(o,
                       conf.level = .9,
                       llam.quant = NULL,
                       span = NULL,
                       ...) {
  qpred <- o$qpred
  qnames <- paste0("q", as.character(qpred))
  qconf <- c(0, 0.5, 1) + c(1, 0, -1) * (1 - conf.level) / 2
  groups <- .binlessGroups(o)

  if (!is.null(llam.quant)) {
    llam.qpred <- .userLlam(llam.quant, qnames, groups, o$strat)
  } else if (!is.null(o$llam.qpred)) {
    llam.qpred <- o$llam.qpred
  } else {
    stop(
      "Must specify llambda for binlessfit. Include binlessaugment() before running binlessfit() for optimized llambda values."
    )
  }
  # binlessaugment() has settled the span (given or searched).
  if (!is.null(o$span)) {
    span <- o$span
  }

  resp <- if (isTRUE(o$loess.ypc)) "l.ypc" else "y"

  if (is.null(o$strat)) {
    rqss.obs.fits <- .fitobs(o$obs, llam.qpred, qpred, resp)
    rqss.sim.fits <- .fitsim(o$sim, llam.qpred, qpred, qconf, resp)
  } else {
    strat <- o$strat
    x.strat <- c("x", names(strat))
    # stratify() has put the strata columns in o$obs; .binlessvpcstats()
    # needs them in o$sim too.
    obs <- o$obs
    sim <- o$sim
    nobs <- nrow(obs)
    nrep <- nrow(sim) / nobs
    for (nm in names(strat)) {
      set(sim, j = nm, value = rep(strat[[nm]], nrep))
    }
    strat.split <- lapply(groups, function(i) obs[i])
    strat.split.sim <- lapply(groups, function(i) {
      sim[as.vector(outer(i, (seq_len(nrep) - 1) * nobs, "+"))]
    })
    rqss.obs.fits <- .fitobs.strat(strat.split, x.strat, llam.qpred, qpred, resp)
    rqss.sim.fits <- .fitsim.strat(
      strat.split.sim, x.strat, llam.qpred, qpred, qconf, resp
    )
  }

  update(
    o,
    rqss.obs.fits = rqss.obs.fits,
    rqss.sim.fits = rqss.sim.fits,
    llam.qpred = llam.qpred,
    span = span,
    conf.level = conf.level
  )
}

# Internal Functions ----

# The basis of the categorical binless GAMs: k = 3, the smallest dimension of
# mgcv's default smooth. (k = 1 was raised to 3 by mgcv with a warning, which a
# blanket suppressWarnings() hid together with every other warning, e.g. on
# fitted probabilities of 0 or 1.) The fit is the same.
.catGam <- function(y, x, sp, data) {
  gam(y ~ s(x, k = 3), family = "binomial", sp = sp, data = data)
}

# Dispatches AIC.gam method
.gam_optimize <- function(sp, y, x, data) {
  AIC(.catGam(y, x, sp, data))
}

.fitcatgam <- function(y, x, sp) {
  fitted(.catGam(y, x, c(sp), data = NULL))
}

# TRUE when a prediction correction (predcorrect()) is in effect.
.isPredCorrected <- function(o) {
  isTRUE(o$cor) && identical(o$cortype, "Prediction")
}

# binless() fits the uncorrected y, so a reference correction (refcorrect(),
# refcorrectCFB()) would silently not be applied.
.checkBinlessCorrection <- function(o) {
  if (isTRUE(o$cor) && identical(o$cortype, "Reference")) {
    stop(
      "binless() cannot use a reference correction (refcorrect(), refcorrectCFB()); use binning() for a reference corrected VPC.",
      call. = FALSE
    )
  }
  invisible(o)
}

# binless() fits curves of the DV over x: neither may be missing, and x must
# take at least three distinct values (overall and in every stratum), which
# the penalty on the changes of slope of the quantile smoothing spline needs.
.checkBinlessData <- function(o) {
  for (nm in c("obs", "sim")) {
    d <- o[[nm]]
    if (is.null(d)) {
      next
    }
    for (v in c("x", "y")) {
      n <- sum(is.na(d[[v]]))
      if (n > 0) {
        stop(
          sprintf(
            "binless() needs %s without NA: %d %s %s value(s) are NA (missing). Remove these records or fill them in.",
            if (v == "x") "x" else "the DV",
            n,
            if (nm == "obs") "observed" else "simulated",
            if (v == "x") "x" else "DV"
          ),
          call. = FALSE
        )
      }
    }
  }
  for (nm in c("obs", "sim")) {
    d <- o[[nm]]
    if (is.null(d)) {
      next
    }
    for (v in c("x", "y")) {
      n <- sum(is.infinite(d[[v]]))
      if (n > 0) {
        stop(
          sprintf(
            "binless() needs finite %s: %d %s %s value(s) are Inf or -Inf.",
            if (v == "x") "x" else "DV",
            n,
            if (nm == "obs") "observed" else "simulated",
            if (v == "x") "x" else "DV"
          ),
          call. = FALSE
        )
      }
    }
  }
  x <- o$obs$x
  if (!is.null(x)) {
    nx <- length(unique(x))
    if (nx < 3) {
      stop(
        sprintf(
          "binless() needs x to take at least three distinct values, but x takes %d%s.",
          nx,
          if (nx == 1) " (x is constant)" else ""
        ),
        call. = FALSE
      )
    }
    if (!is.null(o$strat)) {
      nx <- vapply(.binlessGroups(o), function(i) length(unique(x[i])), integer(1))
      if (any(nx < 3)) {
        stop(
          sprintf(
            "binless() needs x to take at least three distinct values in every stratum, but x takes %s.",
            paste(sprintf("%d in stratum %s", nx[nx < 3], names(nx)[nx < 3]), collapse = ", ")
          ),
          call. = FALSE
        )
      }
    }
  }
  invisible(o)
}

# The criterion for log-lambda is degenerate when the observed values to be
# fitted do not vary: there is nothing to smooth, and no lambda to choose.
.checkVaryingDV <- function(y, groups) {
  const <- vapply(groups, function(i) {
    length(unique(y[i][!is.na(y[i])])) < 2
  }, logical(1))
  if (any(const)) {
    stop(
      sprintf(
        paste0(
          "The observed DV is constant%s, so log-lambda cannot be chosen. ",
          "Give `lambda` (with optimize = FALSE)."
        ),
        if (is.null(names(groups))) {
          ""
        } else {
          paste0(" in stratum ", paste(names(groups)[const], collapse = ", "))
        }
      ),
      call. = FALSE
    )
  }
  invisible(NULL)
}

# With a prediction correction, the censored observed values are left out of
# the fits (and so are those without a corrected value): the observed curve
# of a stratum needs at least three distinct x among the values that remain.
.checkUncensoredX <- function(x, y, groups) {
  nx <- vapply(groups, function(i) {
    length(unique(x[i][!is.na(y[i])]))
  }, integer(1))
  if (any(nx < 3)) {
    stop(
      sprintf(
        paste0(
          "binless() needs x to take at least three distinct values among the ",
          "uncensored observed values (and with a prediction corrected value) ",
          "in every stratum, but x takes %s. Too many values are censored or ",
          "have no corrected value; use a lower LLOQ or fewer strata, or binning()."
        ),
        paste(
          if (is.null(names(nx))) {
            nx
          } else {
            sprintf("%d in stratum %s", nx[nx < 3], names(nx)[nx < 3])
          },
          collapse = ", "
        )
      ),
      call. = FALSE
    )
  }
  invisible(NULL)
}

# The observation rows of each stratum, in the order and with the names of
# o$strat.split (.stratGroups()); a single group of all rows without
# stratification.
.binlessGroups <- function(o) {
  n <- nrow(o$obs)
  if (is.null(o$strat)) {
    return(list(seq_len(n)))
  }
  .stratGroups(o$strat)
}

# The criterion (the SIC, not the AIC) of the quantile smoothing spline that
# binless() minimises over log-lambda, that of AIC(rqss(...), k = -1) for the
# exact fit (.rqssExact(), edf = kinks + 2), or Inf for a fit the search may
# not choose (.llamUsable()). Missing y (e.g. PRED <= 0 under the LOESS
# correction) are left out.
.llamCriterion <- function(llam, tau, x, y) {
  ok <- !is.na(y)
  f <- .rqssExact(x[ok], y[ok], llam, tau)
  if (.llamUsable(f$edf, sum(ok)) && is.finite(f$sic)) f$sic else Inf
}

# "q0.05" or "q0.05 (stratum F)", for messages.
.llamLabel <- function(qname, stratum) {
  if (is.null(stratum)) qname else sprintf("%s (stratum %s)", qname, stratum)
}

# Where the search result s (.searchLlam()) is at an end of the search:
# "lower" or "upper" (an end of the interval), or "usable" (the grid point
# below gave an unusable fit); NA otherwise. No end where every fit beyond it
# is the same fit: at the upper end the straight line (edf 2), which every
# larger lambda gives too; at the lower end a fit with the smallest fidelity
# possible (that of the tau-quantile at each distinct x), which every
# smaller lambda gives too (its fidelity cannot fall further, and it has the
# smallest penalty among the fits with that fidelity).
.llamEnd <- function(s, tau, x, y) {
  if (s$below) {
    return("usable")
  }
  if (s$k != 1 && !s$upper) {
    return(NA_character_)
  }
  ok <- !is.na(y)
  f <- .rqssExact(x[ok], y[ok], s$llam, tau)
  if (s$upper && f$edf > 2) {
    return("upper")
  }
  if (s$k == 1 && !s$upper &&
    f$fidelity > .minFidelity(x[ok], y[ok], tau) * (1 + 1e-9)) {
    return("lower")
  }
  NA_character_
}

# The smallest fidelity (sum of rho_tau of the residuals) of any curve over
# x: that of the best constant at each distinct x, which is one of its
# values.
.minFidelity <- function(x, y, tau) {
  sum(vapply(split(y, x), function(v) {
    min(vapply(v, function(g) {
      r <- v - g
      sum(r * (tau - (r < 0)))
    }, numeric(1)))
  }, numeric(1)))
}

# A fit of n records is usable in the search when its edf is at most n / 2.
# The SIC rewards a fit that interpolates the records: its fidelity, and with
# it log(fidelity), goes to 0 (-Inf) as the curve passes through them, faster
# than the penalty log(n) per edf grows. For the median of pure noise the
# fidelity falls about in proportion to the records not interpolated, n -
# edf, and the SIC then falls with every further interpolated record beyond
# n (1 - 2 / log(n)), which is above n / 2 from n = 55 on; for the 5th and
# 95th percentiles it falls sooner. Beyond about n / 2 the SIC's minimum says
# nothing about the data (on the bundled data, and on simulated designs, the
# SIC is lowest for a near-interpolating fit once the search reaches it), so
# such fits are not candidates. A curve with as many free parameters as half
# the records is far from smooth: no sensible percentile curve is excluded.
.llamUsable <- function(edf, n) {
  edf <= n / 2
}

# The default search interval of log-lambda, relative to log(range of x) of
# the curve: unit-free (x -> a x gives the same fits at lambda -> a lambda).
# c(-3, 4) is about the old absolute c(0, 7) on x in hours over a day (the
# bundled data: log(range) = 2.75), so results there are close to those of
# pmxvpc 1.1. The minimum of the SIC can lie below it: for the bundled data,
# the outer percentiles of simulated designs and the sparse ones the SIC
# went on falling, to minima at -5.5 to -8.3 relative, with curves of edf 23
# to 105 that bend with the noise (on pure noise, too, the SIC prefers such
# curves for the 5th and 95th percentiles with up to a few hundred records).
# A choice at the lower end is warned about. The criterion for the outer
# percentiles is to be revisited; with a different one this interval may
# widen (c(-10, 4) held every minimum seen).
.llamDefault <- c(-3, 4)

# Grid step of the log-lambda search: lambda changes by 5% per step.
.llamStep <- 0.05

# The log-lambda search interval of the curve of x: the user's (in the units
# of x, as lambda), else the default relative to the range of x.
.llamInterval <- function(interval, x) {
  if (!is.null(interval)) {
    return(interval)
  }
  log(diff(range(x))) + .llamDefault
}

# Minimises a criterion that is a jagged, many-step function of its argument,
# on which optimize() alone stops at a local point that differs between
# machines (C6): a grid over the interval (step `by`, both ends included),
# then optimize() between the neighbours of the best grid point, keeping the
# refinement only when it is strictly better.
.searchGrid <- function(f, interval, by) {
  grid <- seq(interval[1], interval[2], by = by)
  if (grid[length(grid)] < interval[2]) {
    grid <- c(grid, interval[2])
  }
  val <- vapply(grid, function(v) {
    r <- f(v)
    if (is.finite(r) || identical(r, -Inf)) r else Inf
  }, numeric(1))
  k <- which.min(val)
  best <- grid[k]
  lims <- grid[c(max(k - 1, 1), min(k + 1, length(grid)))]
  if (lims[2] > lims[1]) {
    ref <- optimize(f, interval = lims)
    if (is.finite(ref$objective) && ref$objective < val[k]) {
      best <- ref$minimum
    }
  }
  best
}

# The log-lambda search. The criterion f (Inf for an unusable fit) is
# evaluated on the grid of step `by` over the interval (both ends included)
# from the upper end down, the smoothest fit first, until the first unusable
# fit: less smoothing would not make it usable again (the edf grows as lambda
# falls). The criterion is a step function of log-lambda: the fit is the
# same for every lambda of a step, so the grid points of the minimum's step
# differ only by rounding, and so would a point that optimize() finds inside
# a step, while the replicates are fitted with the lambda chosen (x in hours
# and in minutes chose 1.14 and 1.11 on the same data). The search takes the
# smallest log-lambda among the grid points at the minimum (to rounding):
# the start of the step, which does not depend on the unit of x or on the
# interval, also on the straight-line fit of every large lambda. A step
# narrower than the grid (5% in lambda) can be missed. Returns list(llam, k,
# m, upper, below): llam the chosen value (NA when no fit is usable), k the
# index of the best grid point among the m, upper TRUE when the upper end of
# the interval is at the minimum too, below TRUE when the grid point below
# the best was unusable.
.searchLlam <- function(f, interval, by = .llamStep) {
  grid <- seq(interval[1], interval[2], by = by)
  if (grid[length(grid)] < interval[2]) {
    grid <- c(grid, interval[2])
  }
  m <- length(grid)
  val <- rep(Inf, m)
  for (k in rev(seq_len(m))) {
    val[k] <- f(grid[k])
    if (!is.finite(val[k])) {
      break
    }
  }
  if (!is.finite(val[m])) {
    return(list(llam = NA_real_, k = NA_integer_, m = m, upper = FALSE, below = TRUE))
  }
  low <- min(val)
  at <- val <= low + 1e-9 * (1 + abs(low))
  k <- which(at)[1]
  list(llam = grid[k], k = k, m = m, upper = at[m], below = k > 1 && !is.finite(val[k - 1]))
}

# TRUE when the AICc of a LOESS fit is not defined: its trace is not a number
# or n - trace - 2 <= 0.
.aiccUndefined <- function(fit) {
  !is.finite(fit$trace.hat) || fit$n - fit$trace.hat - 2 <= 0
}

# The AICc of the LOESS fit of pred on x at `span`, Inf where it is not
# defined: loess() fails (span too small for the data), or n - trace - 2 <= 0
# (the fit has used up the data: the denominator of the AICc is not positive,
# and the fit interpolates, so the prediction correction would be none).
.loessAicc <- function(x, pred, span) {
  fit <- tryCatch(
    suppressWarnings(loess(pred ~ x, data = data.frame(x = x, pred = pred), span = span)),
    error = function(e) NULL
  )
  if (is.null(fit) || .aiccUndefined(fit)) {
    return(Inf)
  }
  a <- .aicc.loess(fit)
  if (is.finite(a)) a else Inf
}

# LOESS span search over [0.1, 0.9], grid step 0.01, minimising AICc
# (Hurvich, Simonoff & Tsai 1998) over the spans where it is defined; the
# others score Inf. An error, naming the stratum (`name`), when none is.
.searchSpan <- function(x, pred, name = NULL) {
  ok <- !is.na(pred)
  x <- x[ok]
  pred <- pred[ok]
  f <- function(span) .loessAicc(x, pred, span)
  # (optimize() warns about the Inf of an undefined span)
  best <- suppressWarnings(.searchGrid(f, interval = c(0.1, 0.9), by = 0.01))
  if (!is.finite(f(best))) {
    stop(
      sprintf(
        "No LOESS span between 0.1 and 0.9 can be fitted to the %d PRED values of %s (too few records, or too few distinct x): the prediction correction needs more data there.",
        length(x),
        if (is.null(name) || is.na(name)) "the data" else paste("stratum", name)
      ),
      call. = FALSE
    )
  }
  best
}

# A span given by the user is used as it is; but where it cannot be fitted,
# that is an error naming the stratum, and where the fit interpolates PRED
# (AICc undefined) the correction is practically none, which is warned about.
.checkUserSpan <- function(x, pred, span, name = NULL) {
  where <- if (is.null(name) || is.na(name)) "the data" else paste("stratum", name)
  ok <- !is.na(pred)
  fit <- tryCatch(
    suppressWarnings(loess(pred ~ x, data = data.frame(x = x[ok], pred = pred[ok]), span = span)),
    error = function(e) {
      stop(
        sprintf(
          "A LOESS fit of PRED with span = %s is not possible in %s (%d values): use a larger `span`.",
          format(span), where, sum(ok)
        ),
        call. = FALSE
      )
    }
  )
  if (.aiccUndefined(fit)) {
    warning(
      sprintf(
        "span = %s makes the LOESS fit of PRED interpolate the %d values of %s: the prediction correction there is (nearly) none. Use a larger `span`.",
        format(span), fit$n, where
      ),
      call. = FALSE
    )
  }
  invisible(span)
}

# The LOESS span per group: the user's span (one value, or one per stratum
# in the order of names(o$strat.split)), else searched.
.binlessSpan <- function(span, groups, x, pred) {
  if (is.null(span)) {
    return(stats::setNames(
      lapply(seq_along(groups), function(k) {
        i <- groups[[k]]
        .searchSpan(x[i], pred[i], name = names(groups)[k])
      }),
      names(groups)
    ))
  }
  span <- unlist(span)
  if (length(span) == 1) {
    span <- rep(span, length(groups))
  }
  if (length(span) != length(groups)) {
    stop(
      sprintf(
        "`span` must have one value, or one per stratum (%d: %s).",
        length(groups),
        paste(names(groups), collapse = ", ")
      ),
      call. = FALSE
    )
  }
  for (k in seq_along(groups)) {
    .checkUserSpan(x[groups[[k]]], pred[groups[[k]]], span[[k]], names(groups)[k])
  }
  stats::setNames(as.list(span), names(groups))
}

# The LOESS prediction correction: within each group, the LOESS fit of PRED on
# x (lpred) replaces PRED, so l.ypc = y * lpred / pred (normal scale) or
# y + lpred - pred (log scale). The simulated rows reuse the observed lpred of
# their row. On the normal scale a record with PRED <= 0 (or a missing PRED)
# gets an NA l.ypc, and a warning gives how many. Censored values get an NA
# l.ypc too. The warning is left out when predcorrect() has been called, which
# has warned about the same records; it stays when the correction is first
# applied here.
.applyLoessCorrection <- function(o, groups, span) {
  l.ypc <- y <- NULL
  x <- o$obs$x
  pred <- o$pred
  lpred <- rep(NA_real_, length(pred))
  for (k in seq_along(groups)) {
    i <- groups[[k]]
    d <- data.frame(x = x[i], pred = pred[i])
    lpred[i] <- fitted(loess(
      pred ~ x,
      data = d,
      span = span[[k]],
      na.action = na.exclude
    ))
  }

  bad <- is.na(pred)
  nmissing <- sum(bad)
  nnonpos <- 0L
  if (!isTRUE(o$cor.log)) {
    nonpos <- !bad & pred <= 0
    nnonpos <- sum(nonpos)
    bad <- bad | nonpos
  }
  if (any(bad) && !.isPredCorrected(o)) {
    what <- c(
      if (nmissing > 0) "a missing PRED",
      if (nnonpos > 0) "PRED <= 0 (not possible on the normal scale)"
    )
    warning(
      sprintf(
        "%d record(s) have %s; their LOESS prediction corrected values are NA.",
        sum(bad),
        paste(what, collapse = " or ")
      ),
      call. = FALSE
    )
  }

  pred[bad] <- NA
  nrep <- nrow(o$sim) / nrow(o$obs)
  if (isTRUE(o$cor.log)) {
    o$obs[, l.ypc := y + (lpred - pred)]
    o$sim[, l.ypc := y + rep(lpred - pred, nrep)]
  } else {
    o$obs[, l.ypc := y * (lpred / pred)]
    o$sim[, l.ypc := y * rep(lpred / pred, nrep)]
  }

  # With censoring, the censored observed and simulated values are left out
  # of the fits, as in PsN (-predcorr with -lloq/-uloq) and in a binned
  # VPC: each simulated value is censored by its own value against the
  # limit of its observation row.
  if (.censoringActive(o$obs)) {
    fl <- .censorFlags(o$obs, o$sim)
    o$obs[fl$obs.blq | fl$obs.alq, l.ypc := NA]
    o$sim[(fl$sim.blq | fl$sim.alq) %in% TRUE, l.ypc := NA]
  }
  o
}

# User lambda in the structure binlessfit() uses: a named vector over the
# percentiles without stratification; with stratification, a list over the
# percentiles of named lists over the strata (in the order of `groups`).
# For a stratified VPC, `userllam` is one vector for every stratum, or a data
# frame with one row per percentile and one column per stratum, named as
# names(o$strat.split) (levels joined by ".", e.g. "F" or "F.Study A") or with
# each level prefixed by its variable ("GENDER_F", "GENDER_F.STUDY_Study A").
.userLlam <- function(userllam, qnames, groups, strat) {
  if (is.null(strat) || !is.data.frame(userllam)) {
    userllam <- unlist(userllam)
    if (length(userllam) != length(qnames)) {
      stop(
        sprintf("`lambda` must have one value per percentile (%d).", length(qnames)),
        call. = FALSE
      )
    }
    if (is.null(strat)) {
      return(stats::setNames(as.numeric(userllam), qnames))
    }
    userllam <- as.data.frame(
      stats::setNames(rep(list(as.numeric(userllam)), length(groups)), names(groups)),
      check.names = FALSE
    )
  }
  userllam <- as.data.frame(userllam)
  if (nrow(userllam) != length(qnames)) {
    stop(
      sprintf(
        "`lambda` must have %d rows, one row per percentile.",
        length(qnames)
      ),
      call. = FALSE
    )
  }

  # The accepted column names of each stratum.
  first <- vapply(groups, function(i) i[1], integer(1))
  lab <- .stratLabels(strat, first)
  # a joined name that two strata share names neither of them
  plain <- ifelse(
    lab$plain %in% lab$plain[duplicated(lab$plain)], NA_character_, lab$plain
  )
  keys <- Map(function(a, b) c(a, b)[!is.na(c(a, b))], plain, lab$prefixed)

  cols <- names(userllam)
  col_of <- vapply(keys, function(k) {
    hit <- which(cols %in% k)
    if (length(hit) == 1) hit else NA_integer_
  }, integer(1))
  unused <- setdiff(seq_along(cols), col_of)
  if (anyNA(col_of) || length(unused) > 0) {
    stop(
      sprintf(
        "`lambda` must have exactly one column per stratum, named as the strata: %s.%s",
        paste0("'", names(groups), "'", collapse = ", "),
        if (length(unused) > 0) {
          paste0(" Not a stratum: ", paste0("'", cols[unused], "'", collapse = ", "), ".")
        } else {
          ""
        }
      ),
      call. = FALSE
    )
  }

  stats::setNames(lapply(seq_along(qnames), function(q) {
    stats::setNames(
      lapply(col_of, function(j) as.numeric(userllam[[j]][q])),
      names(groups)
    )
  }), qnames)
}

# Fitted values of the quantile smoothing spline of y on x at every row. The
# fit uses the rows with a non-missing y only (censored values are left out of
# the fit); the fitted curve is then evaluated at every row whose x lies
# inside the x range of the rows used, also at the x of a row that was left
# out. The curve is piecewise linear between its knots, which are the x of the
# rows used, so linear interpolation of the fitted values is exact there.
# Outside that range there are no data and no curve: NA (Q13). All rows get
# NA when fewer than three distinct x remain (the penalty on the changes of
# slope needs three).
.rqssFitted <- function(x, y, llam, tau) {
  out <- rep(NA_real_, length(y))
  ok <- !is.na(y)
  if (length(unique(x[ok])) < 3) {
    return(out)
  }
  fit <- .rqssExact(x[ok], y[ok], llam, tau)$fitted
  if (all(ok)) {
    return(fit)
  }
  stats::approx(x[ok], fit, xout = x, rule = 1, ties = mean)$y
}

# Below function used for fitting rqss
.fitobs <- function(obs, llam.qpred, qpred, resp = "y") {
  qnames <- paste0("q", as.character(qpred))
  fits <- data.table(x = obs$x)
  for (q in seq_along(qpred)) {
    set(
      fits,
      j = qnames[q],
      value = .rqssFitted(obs$x, obs[[resp]], llam.qpred[[q]], qpred[q])
    )
  }
  obs.fits <- melt(fits, id.vars = "x", measure.vars = qnames)
  setnames(obs.fits, c("variable", "value"), c("qname", "fit"))
}

# Internal Function
.fitobs.strat <- function(strat.split, x.strat, llam.qpred, qpred, resp = "y") {
  qnames <- paste0("q", as.character(qpred))
  fits <- rbindlist(lapply(seq_along(strat.split), function(i) {
    d <- strat.split[[i]]
    f <- d[, x.strat, with = FALSE]
    for (q in seq_along(qpred)) {
      set(
        f,
        j = qnames[q],
        value = .rqssFitted(d$x, d[[resp]], llam.qpred[[q]][[i]][[1]], qpred[q])
      )
    }
    f
  }))
  obs.fits <- melt(fits, id.vars = x.strat, measure.vars = qnames)
  setnames(obs.fits, c("variable", "value"), c("qname", "fit"))
}

# Per replicate, the fits of each percentile (columns qnames) at every row.
.fitrepl <- function(sim, llam, qpred, resp) {
  repl <- NULL
  qnames <- paste0("q", as.character(qpred))
  fits <- sim[, c("x", "repl"), with = FALSE]
  for (q in seq_along(qpred)) {
    v <- rep(NA_real_, nrow(sim))
    for (r in split(seq_len(nrow(sim)), sim$repl)) {
      v[r] <- .rqssFitted(sim$x[r], sim[[resp]][r], llam[[q]], qpred[q])
    }
    set(fits, j = qnames[q], value = v)
  }
  fits
}

# The fewest replicates over which binless() computes a simulated interval
# at an x: PsN's minimum number of simulated samples (see simulated()), or
# all of them when there are fewer.
.minReplicates <- 20L

# Simulated percentile curves over the replicates: the median and the
# confidence limits qconf at every x (and stratum), over one curve value per
# replicate. `sim` has a column repl; at a tied x a replicate has several rows,
# all with the value of its curve there, which count once. A replicate's
# curve is NA outside the x range of its uncensored values (.rqssFitted());
# the statistics at an x are taken over the replicates whose curve exists
# there, and are NA where fewer than min(.minReplicates, number of
# replicates) do.
.simsummary <- function(sim, by, qnames, qconf) {
  nmin <- min(.minReplicates, data.table::uniqueN(sim$repl))
  sim <- sim[, lapply(.SD, mean), by = c(by, "repl"), .SDcols = qnames]
  summ <- function(f, name) {
    s <- sim[,
      lapply(.SD, function(v) if (sum(!is.na(v)) >= nmin) f(v) else NA_real_),
      by = by, .SDcols = qnames
    ]
    s <- melt(s, id.vars = by, measure.vars = qnames)
    setnames(s, c("variable", "value"), c("qname", name))
  }
  md <- summ(function(v) median(v, na.rm = TRUE), "fit")
  lb <- summ(function(v) quantile(v, probs = qconf[[1]], na.rm = TRUE, names = FALSE), "fit.lb")
  ub <- summ(function(v) quantile(v, probs = qconf[[3]], na.rm = TRUE, names = FALSE), "fit.ub")
  md <- md[lb, on = c(by, "qname")]
  md[ub, on = c(by, "qname")]
}

# The proportion of a 0/1 indicator (blq) over x, at the points xout, in %:
# a binomial GAM (mgcv) of the indicator with a cubic regression spline of x
# (min(10, number of distinct x) knots), its smoothing parameter chosen by
# marginal likelihood (ML) for this curve. ML, not REML: with a few BLQ
# records in a curve, REML's smoothing parameter runs to 0 (a spike at each
# BLQ record) or does not converge, while ML is as close to the true
# proportion as REML when there are more. An indicator without variation
# (none or every record BLQ) is that constant.
.blqCurve <- function(x, blq, xout) {
  b <- as.numeric(blq)
  if (all(b == b[1])) {
    return(rep(100 * b[1], length(xout)))
  }
  d <- data.frame(x = x, b = b)
  k <- min(10L, length(unique(x)))
  g <- gam(b ~ s(x, bs = "cr", k = k),
    family = stats::binomial, method = "ML", data = d
  )
  100 * as.numeric(stats::predict(g, newdata = data.frame(x = xout), type = "response"))
}

# pctblq of a binless VPC: at every distinct x (in each stratum), the
# smoothed proportion BLQ of the observed data (y) and the median and the
# limits qconf over the replicates of the same curve fitted to each replicate
# (md, lo, hi), in %. obs.blq and sim.blq are the flags of .censorFlags().
.binlessPctBlq <- function(o, obs.blq, sim.blq, qconf) {
  x <- o$obs$x
  nobs <- length(x)
  nrep <- length(sim.blq) / nobs
  strat <- o$strat
  groups <- .binlessGroups(o)
  rbindlist(lapply(groups, function(i) {
    xi <- x[i]
    ux <- sort(unique(xi))
    sims <- vapply(seq_len(nrep), function(r) {
      .blqCurve(xi, sim.blq[i + (r - 1) * nobs], ux)
    }, numeric(length(ux)))
    q <- apply(matrix(sims, nrow = length(ux)), 1, stats::quantile,
      probs = qconf, names = FALSE
    )
    d <- data.table(x = ux)
    for (nm in names(strat)) {
      set(d, j = nm, value = rep(strat[[nm]][i[1]], length(ux)))
    }
    d[, c("y", "lo", "md", "hi") := list(.blqCurve(xi, obs.blq[i], ux), q[1, ], q[2, ], q[3, ])]
  }))
}

# Internal Function
.fitsim <- function(sim, llam.qpred, qpred, qconf, resp = "y") {
  qnames <- paste0("q", as.character(qpred))
  fits <- .fitrepl(sim, lapply(seq_along(qpred), function(q) llam.qpred[[q]]), qpred, resp)
  .simsummary(fits, "x", qnames, qconf)
}

# Internal Function
.fitsim.strat <- function(strat.split.sim,
                          x.strat,
                          llam.qpred,
                          qpred,
                          qconf,
                          resp = "y") {
  qnames <- paste0("q", as.character(qpred))
  fits <- rbindlist(lapply(seq_along(strat.split.sim), function(i) {
    d <- strat.split.sim[[i]]
    llam <- lapply(seq_along(qpred), function(q) llam.qpred[[q]][[i]][[1]])
    f <- .fitrepl(d, llam, qpred, resp)
    data.table(d[, x.strat, with = FALSE], f[, c("repl", qnames), with = FALSE])
  }))
  .simsummary(fits, x.strat, qnames, qconf)
}

# Internal function for optimizing loess fit
.aicc.loess <- function(fit) {
  # compute AIC_C for a LOESS fit, from:
  # Hurvich, C.M., Simonoff, J.S., and Tsai, C. L. 1998. Smoothing
  # parameter selection in nonparametric regression using an improved
  # Akaike Information Criterion. Journal of the Royal Statistical
  # Society B 60: 271–293.

  stopifnot(inherits(fit, "loess"))
  n <- fit$n
  trace <- fit$trace.hat
  sigma2 <- sum(resid(fit)^2) / (n - 1)
  return(log(sigma2) + 1 + (2 * (trace + 1)) / (n - trace - 2))
}
