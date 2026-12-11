#' Compute VPC statistics
#'
#' Compute predictional interval statistics for VPC
#'
#' @title vpcstats
#' @param o tidyvpc object
#' @param vpc.type Character specifying type of VPC e.g.
#'   \code{"continuous"}(Default), \code{"categorical"}
#' @param qpred Numeric vector of length 3 specifying quantile prediction
#'   interval, default is \strong{c(0.05, 0.5, 0.95)}: three distinct values
#'   strictly between 0 and 1. Only applicable for
#'   \code{vpc.type = "continuous"}
#' @param levels Only for \code{vpc.type = "categorical"}. Optional vector
#'   declaring the categories of the dependent variable. The declared values fix
#'   the set and the order of the categories in the statistics (and so in the
#'   plot); data values that are not among them are an error. By default the
#'   categories are all distinct values found in the observed and simulated data
#'   together, in ascending order. A category that does not occur in the
#'   observed data gets observed proportion 0, and one that does not occur in the
#'   simulated data gets simulated proportions 0.
#' @param ... Not used; must be empty. An unknown or misspelt named argument is an error.
#' @param conf.level Numeric specifying confidence level, strictly between 0 and
#'   1, default is \strong{0.9}
#' @param quantile.type Numeric indicating quantile type. See
#'   \code{\link[stats]{quantile}}. Ignored for continuous binless VPCs, which
#'   do not compute sample quantiles of the simulated statistics.
#' @return Updates \code{tidyvpcobj} with \code{stats} \code{data.table} object
#'   which contains the following columns: \itemize{ \item \code{bin}: the
#'   resulting bin value as specified in `binning()` function \item \code{xbin}:
#'   the midpoint x-value of the observed data points in the bin as specified in
#'   `xbin` argument of `binning()` function \item \code{qname}: the quantiles
#'   specified in `qpred`.  Only returned if `vpc.type = "continuous"` \item
#'   \code{pname}: the categories probability names. Only returned if `vpc.type
#'   = "categorical"` \item \code{y}: the observed y value for the specified
#'   quantile \item \code{lo}: the lower bound of specified confidence interval
#'   for y value in simulated data \item \code{md}: the median y value in
#'   simulated data \item \code{hi}: the upper bound of specified confidence
#'   interval for y value in simulated data }
#'   With censoring (\code{\link{censoring}}), the percentage of values below
#'   and above the limits per bin is returned as \code{pctblq} and
#'   \code{pctalq}; with dropout flags (\code{\link{dropout}}), the percentage
#'   of records after dropout per bin is returned as \code{pctmiss} (not with
#'   unpaired rows, \code{simulated(paired = FALSE)}). The three have the
#'   layout of \code{stats}, without \code{qname}.
#' @seealso \code{\link{observed}} \code{\link{simulated}}
#'   \code{\link{censoring}} \code{\link{dropout}} \code{\link{stratify}}
#'   \code{\link{binning}} \code{\link{binless}} \code{\link{predcorrect}}
#' @examples
#' require(magrittr)
#'
#' obs <- obs_data[MDV == 0]
#' sim <- sim_data[MDV == 0]
#'
#' vpc <- observed(obs, x = TIME, yobs = DV) %>%
#'   simulated(sim, ysim = DV) %>%
#'   binning(bin = NTIME) %>%
#'   vpcstats()
#'
#' # One row per bin and percentile
#' head(vpc$stats)
#'
#' # Other percentiles and confidence level
#' vpc <- vpcstats(vpc, qpred = c(0.1, 0.5, 0.9), conf.level = 0.95)
#' @export
vpcstats <- function(o, ...) UseMethod("vpcstats")

# conf.level: one number strictly between 0 and 1.
.checkConfLevel <- function(conf.level) {
  if (!is.numeric(conf.level) || length(conf.level) != 1 ||
    !is.finite(conf.level) || conf.level <= 0 || conf.level >= 1) {
    stop("`conf.level` must be one number between 0 and 1 (excluded).", call. = FALSE)
  }
  invisible(conf.level)
}

# qpred: three distinct percentiles, strictly between 0 and 1 (the quantile
# regression of the binless VPC, and the SIC that is minimised, need 0 < tau
# < 1).
.checkQpred <- function(qpred) {
  if (!is.numeric(qpred) || length(qpred) != 3 || anyNA(qpred)) {
    stop("`qpred` must be three numbers, without missing values.", call. = FALSE)
  }
  if (any(qpred <= 0 | qpred >= 1)) {
    stop("`qpred` must be between 0 and 1 (both excluded).", call. = FALSE)
  }
  if (anyDuplicated(qpred)) {
    stop("`qpred` must be three distinct percentiles.", call. = FALSE)
  }
  invisible(qpred)
}

#' @rdname vpcstats
#' @export
vpcstats.tidyvpcobj <- function(o,
                                vpc.type = c("continuous", "categorical"),
                                qpred = c(0.05, 0.5, 0.95),
                                conf.level = 0.9,
                                quantile.type = 7,
                                levels = NULL,
                                ...) {
  rlang::check_dots_empty()
  type <- match.arg(vpc.type)
  method <- o$vpc.method

  if (is.null(method$method)) {
    stop(
      "Need to specify binning (binning() or binless()) before calling vpcstats().",
      call. = FALSE
    )
  }
  stopifnot(method$method %in% c("binless", "binning"))
  .checkConfLevel(conf.level)
  if (type == "continuous") {
    .checkQpred(qpred)
  }
  # The plot and the qname levels assume ascending percentiles.
  qpred <- sort(qpred)

  qconf <- c(0, 0.5, 1) + c(1, 0, -1) * (1 - conf.level) / 2

  # The branches below add and drop columns by reference.
  o <- .own(o, c("obs", "sim", ".stratbin", "strat.split"))

  if (type == "continuous") {
    .vpcstats_check_numeric_y(o$obs, o$sim)
  }

  if (method$method == "binless" && type == "continuous") {
    o <- binlessaugment(
      o,
      qpred = qpred,
      interval = method$optimization.interval
    )
    o <- binlessfit(
      o,
      conf.level = conf.level,
      llam.quant = method$lambda,
      span = method$span
    )
  }

  if (type == "categorical") {
    .stopIfDropout(o, "A categorical VPC")
    .stopIfUnpaired(o, "A categorical VPC")
    obs <- o$obs
    sim <- o$sim
    if (.censoringActive(obs)) {
      stop("Censoring not supported for categorical vpc")
    }

    ylvls <- .catlevels(obs$y, sim$y, levels)

    if (method$method == "binless") {
      res <- .vpcstats_cat_binless(
        obs, sim, o$strat, method, ylvls, qconf, quantile.type
      )
      stats <- res$stats
      method <- res$method
    } else {
      if (is.null(o$.stratbin)) {
        stop("Need to specify binning before calling vpcstats.")
      }
      .vpcstats_check_bins(o$.stratbin)
      stats <- .vpcstats_cat_binned(
        obs, sim, o$.stratbin, o$xbin, o$strat, ylvls, qconf, quantile.type
      )
    }

    # update vpc
    update(
      o,
      stats = stats,
      conf.level = conf.level,
      vpc.type = type,
      vpc.method = method
    )
  } else {
    # continuous vpcstats ----
    if (method$method == "binless") {
      .stopIfDropout(o, "binless()")
      .binlessvpcstats(
        o,
        qpred = qpred,
        conf.level = conf.level,
        quantile.type = quantile.type,
        vpc.type = type,
        vpc.method = method
      )
    } else {
      if (is.null(o$.stratbin)) {
        stop("Need to specify binning before calling vpcstats.")
      }
      .vpcstats_check_bins(o$.stratbin)
      .vpcstats_binned(o, qpred, qconf, conf.level, quantile.type, type)
    }
  }
}

# A continuous VPC needs a numeric y-variable, observed and simulated.
.vpcstats_check_numeric_y <- function(obs, sim) {
  for (v in list(list("observed", obs$y), list("simulated", sim$y))) {
    if (is.factor(v[[2]]) || is.character(v[[2]])) {
      stop(
        sprintf(
          "The %s y-variable is a %s: a continuous VPC needs a numeric variable. Convert it with as.numeric(), or use vpc.type = \"categorical\" for categories.",
          v[[1]], if (is.factor(v[[2]])) "factor" else "character vector"
        ),
        call. = FALSE
      )
    }
  }
  invisible(TRUE)
}

# The binning of a binned VPC must have been specified for every stratum.
# (The caller stops when there is no binning at all, so that the error comes
# from vpcstats() itself.)
.vpcstats_check_bins <- function(stratbin) {
  if (any(is.na(stratbin$bin))) {
    warning(
      "There are bins missing. Has binning been specified for all strata?",
      call. = FALSE
    )
  }
  invisible(TRUE)
}

# Lower, median and upper limit of the simulated values by the grouping
# `by`, for the quantiles in `probs` (a function of the quantile type).
.vpcstats_quant2 <- function(y, probs, qname, type) {
  y <- quantile(
    y,
    probs = probs,
    type = type,
    names = FALSE,
    na.rm = TRUE
  )
  setNames(as.list(y), qname)
}

# The percentiles `probs` of y by group; an observation flagged blq (alq)
# counts as -Inf (Inf), and a percentile that is infinite is NA.
.vpcstats_quant1 <- function(y,
                             probs,
                             type,
                             qname = paste0("q", probs),
                             blq = FALSE,
                             alq = FALSE) {
  if (is.null(blq)) {
    blq <- FALSE
  }
  if (is.null(alq)) {
    alq <- FALSE
  }
  blq <- rep(blq, len = length(y))
  alq <- rep(alq, len = length(y))
  y <- ifelse(blq, -Inf, ifelse(alq, Inf, y))
  y <- quantile(
    y,
    probs = probs,
    type = type,
    names = FALSE,
    na.rm = TRUE
  )
  y[y == -Inf] <- NA
  y[y == Inf] <- NA
  qname <- factor(qname, levels = unique(qname))
  data.frame(qname, y)
}

# ---- vpcstats(): categorical VPC ----------------------------------------------

# Categorical binless VPC: a gam fit of the proportion of each category in the
# observed data and in each simulated replicate. Returns the statistics and
# the method, whose sp holds the optimised smoothing parameters (when
# optimize = TRUE).
.vpcstats_cat_binless <- function(obs, sim, strat, method, ylvls, qconf,
                                  quantile.type) {
  repl <- y <- x <- NULL
  . <- list

  xobs <- obs$x
  xsim <- sim$x
  sp <- method$sp

  .stratrepl <- data.table(strat, sim[, .(repl)])

  # obs ----
  obs <- .catdummies(obs, ylvls)

  setnames(obs, paste0("y_", ylvls), paste0("prop", ylvls))
  pobs <- melt(
    obs,
    id.vars = c(names(strat), "x"),
    measure.vars = paste0("prop", ylvls),
    variable.name = "pname",
    value.name = "y"
  )

  pobs.split <- split(pobs, by = c(names(strat), "pname"), sorted = TRUE)

  pobs.split <- pobs.split[lapply(pobs.split, nrow) > 1]

  # Get optimized sp values, only if optimize = TRUE, else, skip this step and directly fit gam with user sp values
  if (method$optimize) {
    sp_opt <- list()
    for (i in seq_along(pobs.split)) {
      sp_opt[[i]] <- pobs.split[[i]][, .(
        sp = optimize(
          .gam_optimize,
          y = y,
          x = x,
          data = pobs.split[[i]],
          interval = if (is.null(method$optimization.interval)) c(0, 7) else method$optimization.interval
        )$minimum
      )]
    }

    names(sp_opt) <- names(pobs.split)
    method$sp <- sp_opt

    for (i in seq_along(pobs.split)) {
      pobs.split[[i]][, y := .fitcatgam(y, x, sp = sp_opt[[i]]$sp)]
    }
  } else {
    sp_opt <- method$sp
    if (length(sp_opt) != length(pobs.split)) {
      # (raised with the call of vpcstats(), the caller of this helper)
      stop(simpleError(
        paste0(
          "`incorrect number of elements specified to `sp` argument in `binless()` function, specify a list of length ",
          length(pobs.split),
          " in the following order: \n",
          paste0(names(pobs.split), collapse = "\n"),
          "\n",
          "Note: Do not specify a value for strata where not data is available."
        ),
        call = sys.call(-1)
      ))
    }
    for (i in seq_along(pobs.split)) {
      pobs.split[[i]][, y := .fitcatgam(y, x, sp = sp_opt[[i]])]
    }
  }
  pobs <- rbindlist(pobs.split)

  # sim ----
  if (!is.null(strat)) {
    sim <- sim[, c(names(strat)) := rep(strat, len = .N), by = .(repl)]
  }

  sim <- .catdummies(sim, ylvls)

  setnames(sim, paste0("y_", ylvls), paste0("prop", ylvls))

  psim <- melt(
    sim,
    id.vars = c(names(.stratrepl), "x"),
    measure.vars = paste0("prop", ylvls),
    variable.name = "pname",
    value.name = "y"
  )

  # Coerce y to double, or else data.table will attempt to coerce to integer and precision is lost
  psim$y <- as.double(psim$y)

  psim.split <- split(psim, by = c(names(strat), "pname"), sorted = TRUE)

  psim.split <- psim.split[lapply(psim.split, nrow) > 1]

  if (method$optimize) {
    for (i in seq_along(psim.split)) {
      psim.split[[i]][,
        y := .fitcatgam(y, x, sp = sp_opt[[i]]$sp),
        by = list(repl)
      ]
    }
  } else {
    for (i in seq_along(psim.split)) {
      psim.split[[i]][,
        y := .fitcatgam(y, x, sp = sp_opt[[i]]),
        by = repl
      ]
    }
  }

  psim <- rbindlist(psim.split)

  .stratbinquant <- psim[, !c("repl", "y")]

  ppsim <- psim[,
    .(
      lo = quantile(y, probs = qconf[[1]], type = quantile.type),
      md = median(y),
      hi = quantile(y, probs = qconf[[3]], type = quantile.type)
    ),
    by = .stratbinquant
  ]

  stats <- unique(pobs[ppsim, on = names(.stratbinquant)])
  setkeyv(stats, c(names(strat), "x"))
  list(stats = stats, method = method)
}

# Categorical binned VPC: the proportion of each category in each bin of the
# observed data and in each simulated replicate.
.vpcstats_cat_binned <- function(obs, sim, stratbin, xbin, strat, ylvls, qconf,
                                 quantile.type) {
  repl <- y <- NULL
  . <- list

  .stratbinrepl <- data.table(stratbin, sim[, .(repl)])

  obs <- .catdummies(obs, ylvls)
  pobs <- obs[,
    lapply(.SD, mean, na.rm = TRUE),
    by = stratbin,
    .SDcols = paste0("y_", ylvls)
  ]
  setnames(pobs, paste0("y_", ylvls), paste0("prop", ylvls))
  pobs <- melt(
    pobs,
    id.vars = names(stratbin),
    measure.vars = paste0("prop", ylvls),
    variable.name = "pname",
    value.name = "y"
  )

  sim <- .catdummies(sim, ylvls)

  psim <- sim[,
    lapply(.SD, mean, na.rm = TRUE),
    by = .stratbinrepl,
    .SDcols = paste0("y_", ylvls)
  ]

  setnames(psim, paste0("y_", ylvls), paste0("prop", ylvls))
  psim <- melt(
    psim,
    id.vars = names(.stratbinrepl),
    measure.vars = paste0("prop", ylvls),
    variable.name = "pname",
    value.name = "y"
  )

  .stratbinquant <- psim[, !c("repl", "y")]

  ppsim <- psim[,
    .(
      lo = quantile(y, probs = qconf[[1]], type = quantile.type),
      md = median(y),
      hi = quantile(y, probs = qconf[[3]], type = quantile.type)
    ),
    by = .stratbinquant
  ]

  stats <- pobs[ppsim, on = names(.stratbinquant)]
  stats <- xbin[stats, on = names(stratbin)]
  setkeyv(stats, c(names(strat), "xbin"))
  stats
}

# ---- vpcstats(): continuous binned VPC ----------------------------------------

# Continuous binned VPC: observed and simulated percentiles by bin, with the
# censoring rules of PsN, and the percentage of censored values by bin.
.vpcstats_binned <- function(o, qpred, qconf, conf.level, quantile.type, type) {
  y <- blq <- alq <- NULL
  . <- list

  # With unpaired rows, the simulated rows outside all bins take no part.
  if (.unpaired(o)) {
    o <- .dropSimOutsideBins(o)
  }
  obs <- o$obs
  sim <- o$sim
  cor <- o$cor
  stratbin <- o$.stratbin
  xbin <- o$xbin

  # The stratum, bin and replicate of every simulated row.
  .stratbinrepl <- data.table(.simStratbin(o), sim[, .(repl)])

  myquant1 <- function(y, probs, blq = FALSE, alq = FALSE) {
    .vpcstats_quant1(y, probs, type = quantile.type, blq = blq, alq = alq)
  }
  myquant2 <- function(y, probs, qname) {
    .vpcstats_quant2(y, probs, qname, type = quantile.type)
  }

  # Censoring flags, one per row, computed once from the full data. The
  # observed rows carry the flags declared in censoring() or observed();
  # each simulated value is censored by its own value against the limit
  # of its own row (PsN's rule).
  fl <- .censorFlags(o)
  # (censoring is active as soon as a finite limit is declared, as in PsN)
  blqActive <- any(fl$obs.blq) || any(is.finite(fl$obs.lloq))
  alqActive <- any(fl$obs.alq) || any(is.finite(fl$obs.uloq))
  # With unpaired rows, the limits of the simulated rows.
  simlim <- if (.unpaired(o)) .simLimits(o)

  # Dropout flags (dropout()): a flagged record is a planned observation
  # after the dropout of the subject. Its value takes no part in the
  # percentiles, and the record is not counted as censored.
  obsMiss <- .obsMiss(o)
  simMiss <- .simMiss(o)

  if (isTRUE(cor)) {
    # With correction, censored values are removed from the observed and
    # the simulated data before the percentiles are computed, as in PsN
    # (-predcorr with -lloq/-uloq). Setting them to NA rather than
    # dropping the rows keeps every bin, also one whose values are all
    # censored (its statistics are then NA).
    obsCens <- fl$obs.blq | fl$obs.alq
    simCens <- (fl$sim.blq | fl$sim.alq) %in% TRUE
    yobs <- replace(obs$ypc, obsCens | obsMiss, NA)
    ysim <- replace(sim$ypc, simCens | simMiss, NA)
    qobs <- data.table(y = yobs)[,
      myquant1(y, probs = qpred),
      by = stratbin
    ]
    .censoredBinsWarning(
      obsCens, simCens, stratbin, .stratbinrepl, obsMiss, simMiss
    )
  } else {
    # Without correction, an observed BLQ (ALQ) value enters the
    # percentile as -Inf (Inf).
    qobs <- data.table(
      y = replace(obs$y, obsMiss, NA),
      blq = fl$obs.blq & !obsMiss,
      alq = fl$obs.alq & !obsMiss
    )[,
      myquant1(y, probs = qpred, blq = blq, alq = alq),
      by = stratbin
    ]
    ysim <- replace(sim$y, simMiss, NA)
  }
  qsim <- data.table(y = ysim)[,
    myquant1(y, probs = qpred),
    by = .stratbinrepl
  ]

  .stratbinquant <- qsim[, !c("repl", "y")]
  qqsim <- qsim[,
    myquant2(y, probs = qconf, qname = c("lo", "md", "hi")),
    by = .stratbinquant
  ]
  stats <- .joinObsSim(qobs, qqsim, names(.stratbinquant), .unpaired(o))
  stats <- xbin[stats, on = names(stratbin)]

  # Without correction, no percentile at or below the LLOQ (at or above
  # the ULOQ) is reported (PsN's rule). Where the limit varies within a
  # bin, the strictest one applies: the highest LLOQ, the lowest ULOQ.
  if (!isTRUE(cor) && (blqActive || alqActive)) {
    stats <- .vpcstats_blank_censored(
      stats, fl, stratbin,
      simlim = simlim, simstratbin = if (!is.null(simlim)) .simStratbin(o)
    )
  }
  setkeyv(stats, c(names(o$strat), "xbin"))

  # The percentage of censored values per bin, from every row that is not
  # after dropout (also with correction, where the censored values are not
  # used otherwise).
  pctblq <- if (blqActive) {
    .vpcstats_pctcens(
      fl$obs.blq, fl$sim.blq, stratbin, .stratbinrepl, xbin, qconf, myquant2,
      o$strat,
      obsKeep = !obsMiss, simKeep = !simMiss, unpaired = .unpaired(o)
    )
  }
  pctalq <- if (alqActive) {
    .vpcstats_pctcens(
      fl$obs.alq, fl$sim.alq, stratbin, .stratbinrepl, xbin, qconf, myquant2,
      o$strat,
      obsKeep = !obsMiss, simKeep = !simMiss, unpaired = .unpaired(o)
    )
  }
  # The percentage of records after dropout per bin, from every row. Not
  # with unpaired rows, where the number of planned records is not known.
  pctmiss <- if (.dropoutDeclared(o) && !.unpaired(o)) {
    .vpcstats_pctcens(
      obsMiss, simMiss, stratbin, .stratbinrepl, xbin, qconf, myquant2,
      o$strat
    )
  }

  # Exponentiate DV related variables if lnDV = TRUE
  if (isTRUE(o$lnDV)) {
    stats <- stats[, y := exp(y)]
    stats <- stats[, lo := exp(lo)]
    stats <- stats[, md := exp(md)]
    stats <- stats[, hi := exp(hi)]
  }

  update(
    o,
    stats = stats,
    pctblq = pctblq,
    pctalq = pctalq,
    pctmiss = pctmiss,
    conf.level = conf.level,
    vpc.type = type
  )
}

# Blanks the percentiles at or below the LLOQ and at or above the ULOQ of
# their bin.
.vpcstats_blank_censored <- function(stats, fl, stratbin, simlim = NULL,
                                     simstratbin = NULL) {
  . <- list
  lim <- data.table(stratbin, lloq = fl$obs.lloq, uloq = fl$obs.uloq)
  # With unpaired rows (`simlim`, the limits of the simulated rows), the
  # strictest limit of a bin is taken over both data sets.
  if (!is.null(simlim)) {
    lim <- rbind(lim, data.table(simstratbin, lloq = simlim$lloq, uloq = simlim$uloq))
  }
  lim <- lim[,
    .(
      lloq = suppressWarnings(max(lloq, na.rm = TRUE)),
      uloq = suppressWarnings(min(uloq, na.rm = TRUE))
    ),
    by = c(names(stratbin))
  ]
  i <- lim[stats, on = names(stratbin), which = TRUE]
  .blankCensored(
    stats,
    lloq = lim$lloq[i],
    uloq = lim$uloq[i]
  )
}

# The percentage of flagged values by bin: observed, and the interval of the
# simulated percentages across the replicates. The percentage is taken over
# the rows in `obsKeep` and `simKeep` (by default every row); a bin, or a
# replicate of a bin, without any such row has a missing percentage.
.vpcstats_pctcens <- function(obsflag, simflag, stratbin, .stratbinrepl, xbin,
                              qconf, myquant2, strat,
                              obsKeep = TRUE, simKeep = TRUE, unpaired = FALSE) {
  y <- .keep <- NULL
  . <- list
  pct <- function(flag, keep) {
    if (any(keep)) 100 * mean(flag[keep]) else NA_real_
  }
  pctobs <- data.table(.cens = obsflag, .keep = obsKeep)[,
    .(y = pct(.cens, .keep)),
    by = stratbin
  ]
  pctsim <- data.table(.cens = simflag, .keep = simKeep)[,
    .(y = pct(.cens, .keep)),
    by = .stratbinrepl
  ]
  .stratbinpct <- pctsim[, !c("repl", "y")]
  qpctsim <- pctsim[,
    myquant2(y, probs = qconf, qname = c("lo", "md", "hi")),
    by = .stratbinpct
  ]
  pct <- .joinObsSim(pctobs, qpctsim, names(.stratbinpct), unpaired)
  pct <- xbin[pct, on = names(stratbin)]
  setkeyv(pct, c(names(strat), "xbin"))
  pct
}

# Categories of a categorical VPC: declared by the user, or the distinct
# values of the observed and simulated data together.
.catlevels <- function(yobs, ysim, levels = NULL) {
  if (is.factor(yobs) || is.factor(ysim)) {
    # Factor levels give the order; compare everything as character.
    chr <- c(as.character(yobs), as.character(ysim))
    found <- unique(c(
      if (is.factor(yobs)) levels(yobs),
      if (is.factor(ysim)) levels(ysim),
      sort(unique(chr))
    ))
    found <- found[found %in% chr]
  } else {
    found <- sort(unique(c(yobs, ysim)))
  }
  if (is.null(levels)) {
    return(found)
  }
  levels <- unique(levels)
  extra <- setdiff(as.character(found), as.character(levels))
  if (length(extra) > 0) {
    stop(
      "The data contain values that are not among the declared `levels`: ",
      paste(extra, collapse = ", "),
      call. = FALSE
    )
  }
  levels
}

# Copy of `dt` with one 0/1 column `y_<level>` per category, also for
# categories that do not occur in `dt`.
.catdummies <- function(dt, ylvls) {
  dt <- copy(dt)
  for (lvl in ylvls) {
    set(dt, j = paste0("y_", lvl), value = as.numeric(!is.na(dt$y) & as.character(dt$y) == as.character(lvl)))
  }
  dt
}

# An object with unpaired rows (simulated(paired = FALSE)) without the
# simulated rows that have no bin: the rows outside all bins, which binning()
# has counted in a warning.
.dropSimOutsideBins <- function(o) {
  keep <- !is.na(o$.simstratbin$bin)
  if (all(keep)) {
    return(o)
  }
  o$sim <- o$sim[keep]
  o$.simstratbin <- o$.simstratbin[keep]
  if (!is.null(o$simpred)) {
    o$simpred <- o$simpred[keep]
  }
  o
}

# The observed statistics of the bins (`obs`) with the simulated intervals of
# the same bins (`sim`), joined on the columns `on`. With paired rows every
# bin has simulated rows. With unpaired rows (`unpaired`) a bin of the
# observed data can be without simulated rows: it keeps its observed
# statistics, with missing intervals.
.joinObsSim <- function(obs, sim, on, unpaired = FALSE) {
  if (unpaired) {
    merge(obs, sim, by = on, all.x = TRUE, sort = FALSE)
  } else {
    obs[sim, on = on]
  }
}
