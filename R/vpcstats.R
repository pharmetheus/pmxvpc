#' Compute VPC statistics
#'
#' Compute predictional interval statistics for VPC
#'
#' @title vpcstats
#' @param o tidyvpc object
#' @param vpc.type Character specifying type of VPC e.g.
#'   \code{"continuous"}(Default), \code{"categorical"}
#' @param qpred Numeric vector of length 3 specifying quantile prediction
#'   interval, default is \strong{c(0.05, 0.5, 0.95)}. Only applicable for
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
#' @param conf.level Numeric specifying confidence level, default is
#'   \strong{0.9}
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
#' @seealso \code{\link{observed}} \code{\link{simulated}}
#'   \code{\link{censoring}} \code{\link{stratify}} \code{\link{binning}}
#'   \code{\link{binless}} \code{\link{predcorrect}}
#' @export
vpcstats <- function(o, ...) UseMethod("vpcstats")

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

  stopifnot(method$method %in% c("binless", "binning"))
  stopifnot(length(qpred) == 3)
  # The plot and the qname levels assume ascending percentiles.
  qpred <- sort(qpred)

  repl <- ypc <- y <- x <- blq <- lloq <- alq <- uloq <- .cens <- NULL
  . <- list
  qconf <- c(0, 0.5, 1) + c(1, 0, -1) * (1 - conf.level) / 2

  # The branches below add and drop columns by reference.
  o <- .own(o, c("obs", "sim", ".stratbin", "strat.split"))
  obs <- o$obs
  sim <- o$sim
  cor <- o$cor
  stratbin <- o$.stratbin
  xbin <- o$xbin
  strat <- o$strat

  if (type == "continuous") {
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
  }

  if (method$method == "binless" && type == "continuous") {
    o <- pmxvpc:::binlessaugment(
      o,
      qpred = qpred,
      interval = method$optimization.interval,
      loess.ypc = method$loess.ypc
    )
    o <- pmxvpc:::binlessfit(
      o,
      conf.level = conf.level,
      llam.quant = method$lambda,
      span = method$span
    )
  }

  if (type == "categorical") {
    isCensoredObs <- pmxvpc:::.isCensored(obs)
    if (isCensoredObs) {
      stop("Censoring not supported for categorical vpc")
    }

    ylvls <- .catlevels(obs$y, sim$y, levels)

    # categorical binless vpcstats() ----
    if (method$method == "binless") {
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
              interval = method$optimization.interval
            )$minimum
          )]
        }

        names(sp_opt) <- names(pobs.split)
        method$sp <- sp_opt

        for (i in seq_along(pobs.split)) {
          pobs.split[[i]][, y := pmxvpc:::.fitcatgam(y, x, sp = sp_opt[[i]]$sp)]
        }
      } else {
        sp_opt <- method$sp
        if (length(sp_opt) != length(pobs.split)) {
          stop(paste0(
            "`incorrect number of elements specified to `sp` argument in `binless()` function, specify a list of length ",
            length(pobs.split),
            " in the following order: \n",
            paste0(names(pobs.split), collapse = "\n"),
            "\n",
            "Note: Do not specify a value for strata where not data is available."
          ))
        }
        for (i in seq_along(pobs.split)) {
          pobs.split[[i]][, y := pmxvpc:::.fitcatgam(y, x, sp = sp_opt[[i]])]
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
            y := pmxvpc:::.fitcatgam(y, x, sp = sp_opt[[i]]$sp),
            by = list(repl)
          ]
        }
      } else {
        for (i in seq_along(psim.split)) {
          psim.split[[i]][,
            y := pmxvpc:::.fitcatgam(y, x, sp = sp_opt[[i]]),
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
    } else {
      # categorical binning vpcstats() ----
      if (is.null(stratbin)) {
        stop("Need to specify binning before calling vpcstats.")
      }
      if (any(is.na(stratbin$bin))) {
        warning(
          "There are bins missing. Has binning been specified for all strata?",
          call. = FALSE
        )
      }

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
      qconf <- c(0, 0.5, 1) + c(1, 0, -1) * (1 - conf.level) / 2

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
      setkeyv(stats, c(names(o$strat), "xbin"))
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
      pmxvpc:::.binlessvpcstats(
        o,
        qpred = qpred,
        conf.level = conf.level,
        quantile.type = quantile.type,
        vpc.type = type,
        vpc.method = method
      )
    } else {
      if (is.null(stratbin)) {
        stop("Need to specify binning before calling vpcstats.")
      }
      if (any(is.na(stratbin$bin))) {
        warning(
          "There are bins missing. Has binning been specified for all strata?",
          call. = FALSE
        )
      }

      .stratbinrepl <- data.table(stratbin, sim[, .(repl)])

      myquant1 <- function(y,
                           probs,
                           qname = paste0("q", probs),
                           type = quantile.type,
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

      myquant2 <- function(y,
                           probs,
                           qname = paste0("q", probs),
                           type = quantile.type) {
        y <- quantile(
          y,
          probs = probs,
          type = type,
          names = FALSE,
          na.rm = TRUE
        )
        setNames(as.list(y), qname)
      }

      # Censoring flags, one per row, computed once from the full data. The
      # observed rows carry the flags declared in censoring() or observed();
      # each simulated value is censored by its own value against the limit
      # of its observation row (PsN's rule).
      fl <- .censorFlags(obs, sim)
      blqActive <- any(fl$obs.blq)
      alqActive <- any(fl$obs.alq)

      if (isTRUE(cor)) {
        # With correction, censored values are removed from the observed and
        # the simulated data before the percentiles are computed, as in PsN
        # (-predcorr with -lloq/-uloq). Setting them to NA rather than
        # dropping the rows keeps every bin, also one whose values are all
        # censored (its statistics are then NA).
        obsCens <- fl$obs.blq | fl$obs.alq
        simCens <- (fl$sim.blq | fl$sim.alq) %in% TRUE
        yobs <- replace(obs$ypc, obsCens, NA)
        ysim <- replace(sim$ypc, simCens, NA)
        qobs <- data.table(y = yobs)[,
          myquant1(y, probs = qpred),
          by = stratbin
        ]
        .censoredBinsWarning(obsCens, simCens, stratbin, .stratbinrepl)
      } else {
        # Without correction, an observed BLQ (ALQ) value enters the
        # percentile as -Inf (Inf).
        qobs <- data.table(y = obs$y, blq = fl$obs.blq, alq = fl$obs.alq)[,
          myquant1(y, probs = qpred, blq = blq, alq = alq),
          by = stratbin
        ]
        ysim <- sim$y
      }
      qsim <- data.table(y = ysim)[,
        myquant1(y, probs = qpred),
        by = .stratbinrepl
      ]

      .stratbinquant <- qsim[, !c("repl", "y")]
      qconf <- c(0, 0.5, 1) + c(1, 0, -1) * (1 - conf.level) / 2
      qqsim <- qsim[,
        myquant2(y, probs = qconf, qname = c("lo", "md", "hi")),
        by = .stratbinquant
      ]
      stats <- qobs[qqsim, on = names(.stratbinquant)]
      stats <- xbin[stats, on = names(stratbin)]

      # Without correction, no percentile at or below the LLOQ (at or above
      # the ULOQ) is reported (PsN's rule). Where the limit varies within a
      # bin, the strictest one applies: the highest LLOQ, the lowest ULOQ.
      if (!isTRUE(cor) && (blqActive || alqActive)) {
        lim <- data.table(lloq = fl$obs.lloq, uloq = fl$obs.uloq)[,
          .(
            lloq = suppressWarnings(max(lloq, na.rm = TRUE)),
            uloq = suppressWarnings(min(uloq, na.rm = TRUE))
          ),
          by = stratbin
        ]
        i <- lim[stats, on = names(stratbin), which = TRUE]
        stats <- .blankCensored(
          stats,
          lloq = lim$lloq[i],
          uloq = lim$uloq[i]
        )
      }
      setkeyv(stats, c(names(o$strat), "xbin"))

      # The percentage of censored values per bin, from every row (also with
      # correction, where the censored values are not used otherwise).
      pctcens <- function(obsflag, simflag) {
        pctobs <- data.table(.cens = obsflag)[,
          .(y = 100 * mean(.cens)),
          by = stratbin
        ]
        pctsim <- data.table(.cens = simflag)[,
          .(y = 100 * mean(.cens)),
          by = .stratbinrepl
        ]
        .stratbinpct <- pctsim[, !c("repl", "y")]
        qpctsim <- pctsim[,
          myquant2(y, probs = qconf, qname = c("lo", "md", "hi")),
          by = .stratbinpct
        ]
        pct <- pctobs[qpctsim, on = names(.stratbinpct)]
        pct <- xbin[pct, on = names(stratbin)]
        setkeyv(pct, c(names(o$strat), "xbin"))
        pct
      }
      pctblq <- if (blqActive) pctcens(fl$obs.blq, fl$sim.blq)
      pctalq <- if (alqActive) pctcens(fl$obs.alq, fl$sim.alq)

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
        conf.level = conf.level,
        vpc.type = type
      )
    }
  }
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
