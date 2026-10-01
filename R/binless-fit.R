.binlessvpcstats <- function(o,
                             qpred = c(0.05, 0.5, 0.95),
                             conf.level = 0.9,
                             quantile.type = 7,
                             vpc.type,
                             ...) {
  y <- x <- blq <- fit <- . <- repl <- cprop <- rqssmed <- llam.med <- c.rqssmed <- NULL

  obs.fits <- o$rqss.obs.fits
  sim.fits <- o$rqss.sim.fits
  obs <- o$obs
  sim <- o$sim
  cor <- o$cor
  xbinless <- o$obs$x

  if (!is.null(o$strat)) {
    stratx <- obs.fits[, list(x, o$strat)]
    x.binless <- c("x", "qname", names(o$strat))
  } else {
    x.binless <- c("x", "qname")
  }

  qpred <- o$qpred
  conf.level <- o$conf.level
  qconf <- c(0, 0.5, 1) + c(1, 0, -1) * (1 - conf.level) / 2

  if (!is.null(obs$blq) && any(obs$blq)) {
    if (!is.null(o$strat)) {
      stratlloq <- c(names(o$strat), "lloq")
      lloq <- obs[, stratlloq, with = FALSE]
      lloq <- unique(lloq)
      obs.fits <- obs.fits[lloq, on = names(o$strat)]
    } else {
      obs.fits[, lloq := rep(obs$lloq, len = .N)]
    }
    obs.fits[, blq := ifelse(fit < lloq, TRUE, FALSE)]
  }

  obs.fits <- setnames(
    obs.fits[, lapply(.SD, median), by = x.binless],
    "fit",
    "y"
  )
  sim.fits <- setnames(
    sim.fits,
    c("fit", "fit.lb", "fit.ub"),
    c("md", "lo", "hi")
  )

  if (!is.null(obs$blq) && any(obs$blq)) {
    # setorder() and `:=` below must not reach the caller's tables.
    obs <- copy(obs)
    sim <- copy(sim)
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

  if (!is.null(obs$blq) && any(obs$blq)) {
    if (is.null(o$strat)) {
      sim[, lloq := rep(obs$lloq, len = .N)]
      sim[, blq := (y < lloq)]
      setorder(obs, cols = x)
      cprop.obs <- obs[, cprop := cumsum(blq) / seq_along(blq)]

      sic.cprop <- function(llam) {
        a <- AIC(
          rqss(
            cprop ~
              qss(x, lambda = exp(llam)),
            tau = 0.5,
            na.action = na.exclude,
            data = cprop.obs
          ),
          k = -1
        )
      }
      llam.med.cprop <- optimize(sic.cprop, interval = c(0, 7))$min

      med.obs.cprop <- rqss(
        cprop ~ qss(x, lambda = exp(llam.med.cprop)),
        tau = 0.50,
        data = cprop.obs
      )
      cprop.obs$med <- fitted(med.obs.cprop)

      setorder(sim, repl, x)[,
        cprop := cumsum(blq) / seq_along(blq),
        by = list(repl)
      ]

      suppressWarnings(sim[,
        rqssmed := fitted(rqss(
          cprop ~ qss(x, lambda = exp(llam.med.cprop)),
          tau = 0.5,
          na.action = na.exclude,
          .SD
        )),
        by = .(repl)
      ])

      u.x <- unique(cprop.obs$x) # %#
      med.obs.cprop <- tapply(cprop.obs$med, cprop.obs$x, median)
      med.sims.blq <- tapply(sim$rqssmed, sim$x, median)
      med.sims.blq.lb <- tapply(
        sim$rqssmed,
        sim$x,
        quantile,
        probs = c(qconf[[1]])
      )
      med.sims.blq.ub <- tapply(
        sim$rqssmed,
        sim$x,
        quantile,
        probs = c(qconf[[3]])
      )
      pctblq <- data.table(cbind(
        u.x,
        med.obs.cprop,
        med.sims.blq.lb,
        med.sims.blq,
        med.sims.blq.ub
      ))

      setnames(pctblq, c("x", "y", "lo", "md", "hi"))
    } else {
      strat <- o$strat
      strat.split <- split(obs, strat)
      strat.split <- strat.split[lapply(strat.split, NROW) > 0]
      x.strat <- c("x", names(strat))
      sim[, lloq := rep(obs$lloq, len = .N), by = names(strat)]
      sim[, blq := (y < lloq)]
      stratx.binless <- obs[, list(x, o$strat)]
      stratxrepl <- data.table(stratx.binless, sim[, .(repl)])
      strat.split.sim <- split(sim, strat)
      strat.split.sim <- strat.split.sim[lapply(strat.split.sim, NROW) > 0]
      sic.strat.cprop <- function(llam) {
        a <- AIC(
          rqss(
            cprop ~
              qss(x, lambda = exp(llam)),
            tau = .5,
            na.action = na.exclude,
            data = strat.split[[i]]
          ),
          k = -1
        )
      }
      llam.strat.med.cprop <- vector("list", length(strat.split))
      for (i in seq_along(strat.split)) {
        setorder(strat.split[[i]], cols = x)
        strat.split[[i]] <- strat.split[[i]][
          ,
          cprop := cumsum(blq) / seq_along(blq)
        ]
        llam.strat.med.cprop[[i]] <- strat.split[[i]][, .(
          llam.med = optimize(sic.strat.cprop, interval = c(0, 7))$min
        )][, .(med = unlist(llam.med))]
        strat.split[[i]][
          ,
          c.rqssmed := fitted(rqss(
            cprop ~ qss(x, lambda = exp(llam.strat.med.cprop[[i]][[1]])),
            tau = .5,
            na.action = na.exclude,
            data = strat.split[[i]]
          ))
        ]
      }

      obs.cprop <- rbindlist(strat.split)
      obs.cprop <- setnames(
        obs.cprop[,
          lapply(.SD, median, na.rm = TRUE),
          by = x.strat,
          .SDcols = "c.rqssmed"
        ],
        "c.rqssmed",
        "y"
      )

      for (i in seq_along(strat.split.sim)) {
        setorder(strat.split.sim[[i]], cols = repl, x)
        strat.split.sim[[i]] <- strat.split.sim[[i]][,
          cprop := cumsum(blq) / seq_along(blq),
          by = .(repl)
        ]
        strat.split.sim[[i]][,
          c.rqssmed := fitted(rqss(
            cprop ~ qss(x, lambda = exp(llam.strat.med.cprop[[i]][[1]])),
            tau = .5,
            na.action = na.exclude,
            .SD
          )),
          by = .(repl)
        ]
      }

      sim.cprop <- rbindlist(strat.split.sim)
      sim.med <- setnames(
        sim.cprop[,
          lapply(.SD, median, na.rm = TRUE),
          by = x.strat,
          .SDcols = "c.rqssmed"
        ],
        "c.rqssmed",
        "md"
      )
      sim.lb <- setnames(
        sim.cprop[,
          lapply(.SD, quantile, probs = qconf[[1]]),
          by = x.strat,
          .SDcols = "c.rqssmed"
        ],
        "c.rqssmed",
        "lo"
      )
      sim.ub <- setnames(
        sim.cprop[,
          lapply(.SD, quantile, probs = qconf[[3]]),
          by = x.strat,
          .SDcols = "c.rqssmed"
        ],
        "c.rqssmed",
        "hi"
      )

      pctblq <- obs.cprop[sim.med, on = x.strat]
      pctblq <- pctblq[sim.lb, on = x.strat]
      pctblq <- pctblq[sim.ub, on = x.strat]
    }
  } else {
    pctblq <- NULL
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

binlessaugment <- function(o,
                           qpred = c(0.05, 0.50, 0.95),
                           interval = c(0, 7),
                           loess.ypc = FALSE,
                           ...) {
  l.ypc <- strat.split <- y <- NULL

  qpred <- sort(qpred)
  obs <- o$obs
  log <- o$cor.log

  if (!is.null(o$strat.split)) {
    strat.split <- o$strat.split
  }

  environment(.autoloess) <- environment()

  if (loess.ypc) {
    # Split data on strata to optimize loess
    if (!is.null(o$strat)) {
      pred <- o$pred
      obs <- cbind(obs, pred)
      strat <- o$strat
      strat.split <- split(obs, strat) # JC
      strat.split <- strat.split[lapply(strat.split, NROW) > 0] # added
      loess.mod.strat <- vector("list", length(strat.split))
      names(loess.mod.strat) <- names(strat.split)
      if (isTRUE(o$cor.log)) {
        for (i in seq_along(strat.split)) {
          loess.mod.strat[[i]] <- pmxvpc:::.autoloess(loess(
            pred ~ x,
            span = .5,
            data = strat.split[[i]]
          ))
          strat.split[[i]][
            ,
            lpred := fitted(loess(
              pred ~ x,
              span = loess.mod.strat[[i]]$span,
              na.action = na.exclude
            ))
          ]
          strat.split[[i]][, l.ypc := (lpred - pred) + y]
        }
      } else {
        for (i in seq_along(strat.split)) {
          loess.mod.strat[[i]] <- pmxvpc:::.autoloess(loess(
            pred ~ x,
            span = .5,
            data = strat.split[[i]]
          ))
          strat.split[[i]][
            ,
            lpred := fitted(loess(
              pred ~ x,
              span = loess.mod.strat[[i]]$span,
              na.action = na.exclude
            ))
          ]
          strat.split[[i]][, l.ypc := (lpred / pred) * y]
        }
      }
      span <- pmxvpc:::.getspan(loess.mod.strat)
    } else {
      pred <- o$pred
      obs <- cbind(obs, pred)
      loess.mod <- pmxvpc:::.autoloess(loess(pred ~ x, span = .5, data = obs))
      lpred <- fitted(loess.mod$fit)
      span <- loess.mod$span
      if (isTRUE(o$cor.log)) {
        obs[, l.ypc := (lpred - pred) + y]
      } else {
        obs[, l.ypc := (lpred / pred) * y]
      }
    }
  }

  if (!loess.ypc && !is.null(o$strat)) {
    strat <- o$strat
    strat.split <- split(obs, strat)
    strat.split <- strat.split[lapply(strat.split, NROW) > 0]
  }

  # Internal Function
  .sic.strat.ypc <- function(llam, quant) {
    a <- AIC(
      rqss(
        l.ypc ~
          qss(x, lambda = exp(llam)),
        tau = quant,
        na.action = na.exclude,
        data = strat.split[[i]]
      ),
      k = -1
    )
  }
  .sic.strat <- function(llam, quant) {
    a <- AIC(
      rqss(
        y ~
          qss(x, lambda = exp(llam)),
        tau = quant,
        na.action = na.exclude,
        data = strat.split[[i]]
      ),
      k = -1
    )
  }

  .sic.ypc <- function(llam, quant) {
    a <- AIC(
      rqss(
        l.ypc ~
          qss(x, lambda = exp(llam)),
        tau = quant,
        na.action = na.exclude,
        data = obs
      ),
      k = -1
    )
  }

  .sic <- function(llam, quant) {
    a <- AIC(
      rqss(
        y ~
          qss(x, lambda = exp(llam)),
        tau = quant,
        na.action = na.exclude,
        data = obs
      ),
      k = -1
    )
  }

  if (loess.ypc) {
    if (!is.null(o$strat)) {
      llamoptimize <- .sic.strat.ypc
    } else {
      llamoptimize <- .sic.ypc
    }
  }

  if (!loess.ypc) {
    span <- NULL
    if (!is.null(o$strat)) {
      llamoptimize <- .sic.strat
    } else {
      llamoptimize <- .sic
    }
  }

  environment(llamoptimize) <- environment()
  . <- list
  if (!is.null(o$strat.split)) {
    llam.strat.lo <- vector("list", length(strat.split))
    llam.strat.med <- vector("list", length(strat.split))
    llam.strat.hi <- vector("list", length(strat.split))

    for (i in seq_along(strat.split)) {
      llam.strat.lo[[i]] <- strat.split[[i]][, .(
        llam.lo = optimize(
          llamoptimize,
          quant = qpred[1],
          interval = interval
        )$min
      )][, .(lo = unlist(llam.lo))]
      names(llam.strat.lo) <- names(strat.split)
      setnames(llam.strat.lo[[i]], paste0("q", qpred[1]))
      llam.strat.med[[i]] <- strat.split[[i]][, .(
        llam.med = optimize(
          llamoptimize,
          quant = qpred[2],
          interval = interval
        )$min
      )][, .(med = unlist(llam.med))]
      names(llam.strat.med) <- names(strat.split)
      setnames(llam.strat.med[[i]], paste0("q", qpred[2]))
      llam.strat.hi[[i]] <- strat.split[[i]][, .(
        llam.hi = optimize(
          llamoptimize,
          quant = qpred[3],
          interval = interval
        )$min
      )][, .(hi = unlist(llam.hi))]
      names(llam.strat.hi) <- names(strat.split)
      setnames(llam.strat.hi[[i]], paste0("q", qpred[3]))
    }

    llam.qpred <- cbind(list(llam.strat.lo, llam.strat.med, llam.strat.hi))
    names(llam.qpred) <- paste0("q", qpred)
  } else {
    llam.lo <- obs[, .(
      llam.lo = optimize(
        llamoptimize,
        quant = qpred[1],
        interval = interval
      )$min
    )]
    llam.med <- obs[, .(
      llam.med = optimize(
        llamoptimize,
        quant = qpred[2],
        interval = interval
      )$min
    )]
    llam.hi <- obs[, .(
      llam.hi = optimize(
        llamoptimize,
        quant = qpred[3],
        interval = interval
      )$min
    )]

    llam.qpred <- c(llam.lo, llam.med, llam.hi)
    names(llam.qpred) <- paste0("q", qpred)
    llam.qpred <- unlist(llam.qpred)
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
  y <- l.ypc <- repl <- NULL
  . <- list
  qpred <- o$qpred
  qnames <- paste0("q", as.character(qpred))
  qconf <- c(0, 0.5, 1) + c(1, 0, -1) * (1 - conf.level) / 2

  obs <- o$obs
  sim <- o$sim

  if (isTRUE(o$loess.ypc)) {
    pred <- o$pred
    obs <- cbind(obs, pred)
    sim[, pred := rep(pred, len = .N), by = .(repl)]
    if (is.null(span)) {
      span <- o$span
    }
  }
  getllam <- function(qnames, userllam, stratlev) {
    userllam <- as.data.frame(userllam)
    userllam <- userllam[, order(names(userllam))]
    llam.list <- vector("list", length(qnames))
    names(llam.list) <- qnames
    if (stratlev == 2) {
      for (i in seq_along(llam.list)) {
        llam.list[[i]] <- list(lambda = userllam[i, 1], lambda = userllam[i, 2])
      }
    }
    if (stratlev == 3) {
      for (i in seq_along(llam.list)) {
        llam.list[[i]] <- list(
          lambda = userllam[i, 1],
          lambda = userllam[i, 2],
          lambda = userllam[i, 3]
        )
      }
    }
    if (stratlev == 4) {
      for (i in seq_along(llam.list)) {
        llam.list[[i]] <- list(
          lambda = userllam[i, 1],
          lambda = userllam[i, 2],
          lambda = userllam[i, 3],
          lambda = userllam[i, 4]
        )
      }
    }
    if (stratlev == 5) {
      for (i in seq_along(llam.list)) {
        llam.list[[i]] <- list(
          lambda = userllam[i, 1],
          lambda = userllam[i, 2],
          lambda = userllam[i, 3],
          lambda = userllam[i, 4],
          lambda = userllam[i, 5]
        )
      }
    }
    names(llam.list[[1]]) <- names(o$strat.split)
    names(llam.list[[2]]) <- names(o$strat.split)
    names(llam.list[[3]]) <- names(o$strat.split)
    return(llam.list)
  }

  if (is.null(llam.quant)) {
    if (is.null(o$llam.qpred)) {
      stop(
        "Must specify llambda for binlessfit. Include binlessaugment() before running binlessfit() for optimized llambda values using AIC."
      )
    } else {
      llam.qpred <- o$llam.qpred
    }
  } else if (!is.null(llam.quant) && !is.null(o$strat)) {
    stratlev <- lapply(o$strat, unique)
    stratlev <- length(stratlev[[1]])
    llam.qpred <- getllam(qnames, llam.quant, stratlev)
  } else {
    llam.qpred <- llam.quant
  }

  if (is.null(span)) {
    if (!is.null(o$span) && isTRUE(o$loess.ypc)) {
      span <- o$span
    } else {
      span <- o$span
    }
  }

  if (!is.null(o$strat)) {
    strat <- o$strat
    strat.split <- split(obs, strat)
    strat.split <- strat.split[lapply(strat.split, NROW) > 0]
    x.strat <- c("x", names(strat))
    sim.strat <- sim[, c(names(strat)) := rep(strat, len = .N), by = .(repl)]
    strat.split.sim <- split(sim, strat)
    strat.split.sim <- strat.split.sim[lapply(strat.split.sim, NROW) > 0]
  }

  if (isTRUE(o$loess.ypc) && !is.null(o$strat)) {
    if (isTRUE(o$cor.log)) {
      for (i in seq_along(strat.split)) {
        strat.split[[i]][
          ,
          l.ypc := y +
            (fitted(loess(
              pred ~ x,
              span = span[[i]],
              na.action = na.exclude,
              .SD
            )) -
              pred)
        ]
      }
    } else {
      for (i in seq_along(strat.split)) {
        strat.split[[i]][
          ,
          l.ypc := y *
            (fitted(loess(
              pred ~ x,
              span = span[[i]],
              na.action = na.exclude,
              .SD
            )) /
              pred)
        ]
      }
    }
    obs <- rbindlist(strat.split)
    o <- update(o, obs = obs)
  }

  if (isTRUE(o$loess.ypc) && is.null(o$strat)) {
    if (isTRUE(o$cor.log)) {
      obs[
        ,
        l.ypc := y +
          (fitted(loess(pred ~ x, span = span, na.action = na.exclude, .SD)) -
            pred)
      ]
    } else {
      obs[
        ,
        l.ypc := y *
          (fitted(loess(pred ~ x, span = span, na.action = na.exclude, .SD)) /
            pred)
      ]
    }
    o <- update(o, obs = obs)
  }

  if (is.null(o$strat)) {
    if (isTRUE(o$loess.ypc)) {
      rqss.obs.fits <- pmxvpc:::.fitobs(obs, llam.qpred, qpred, l.ypc = TRUE)
      if (isTRUE(o$cor.log)) {
        rqss.sim.fits <- pmxvpc:::.fitsim(
          sim,
          llam.qpred,
          span,
          qpred,
          qconf,
          l.ypc = TRUE,
          log = TRUE
        )
      } else {
        rqss.sim.fits <- pmxvpc:::.fitsim(
          sim,
          llam.qpred,
          span,
          qpred,
          qconf,
          l.ypc = TRUE
        )
      }
    } else {
      rqss.obs.fits <- pmxvpc:::.fitobs(obs, llam.qpred, qpred)
      rqss.sim.fits <- pmxvpc:::.fitsim(
        sim,
        llam.qpred,
        qpred = qpred,
        qconf = qconf
      )
    }
  }

  if (!is.null(o$strat)) {
    if (isTRUE(o$loess.ypc)) {
      if (isTRUE(o$cor.log)) {
        rqss.obs.fits <- pmxvpc:::.fitobs.strat(
          strat.split = strat.split,
          x.strat = x.strat,
          llam.qpred = llam.qpred,
          qpred = qpred,
          l.ypc = TRUE
        )
        rqss.sim.fits <- pmxvpc:::.fitsim.strat(
          strat.split.sim = strat.split.sim,
          x.strat = x.strat,
          llam.qpred = llam.qpred,
          span = span,
          qpred = qpred,
          qconf = qconf,
          l.ypc = TRUE,
          log = TRUE
        )
      } else {
        rqss.obs.fits <- pmxvpc:::.fitobs.strat(
          strat.split = strat.split,
          x.strat = x.strat,
          llam.qpred = llam.qpred,
          qpred = qpred,
          l.ypc = TRUE
        )
        rqss.sim.fits <- pmxvpc:::.fitsim.strat(
          strat.split.sim = strat.split.sim,
          x.strat = x.strat,
          llam.qpred = llam.qpred,
          span = span,
          qpred = qpred,
          qconf = qconf,
          l.ypc = TRUE
        )
      }
    } else {
      rqss.obs.fits <- pmxvpc:::.fitobs.strat(
        strat.split = strat.split,
        x.strat = x.strat,
        llam.qpred = llam.qpred,
        qpred = qpred
      )
      rqss.sim.fits <- pmxvpc:::.fitsim.strat(
        strat.split.sim = strat.split.sim,
        x.strat = x.strat,
        llam.qpred = llam.qpred,
        qpred = qpred,
        qconf = qconf
      )
    }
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

# Dispatches AIC.gam method
.gam_optimize <- function(sp, y, x, data) {
  suppressWarnings(
    AIC(gam(y ~ s(x, k = 1), sp = sp, family = "binomial", data = data))
  )
}

.fitcatgam <- function(y, x, sp) {
  suppressWarnings(
    fitted(gam(y ~ s(x, k = 1), family = "binomial", sp = c(sp)))
  )
}

# Below function used for fitting rqss
.fitobs <- function(obs, llam.qpred, qpred, l.ypc = FALSE) {
  rqsslo <- rqssmed <- rqsshi <- NULL
  qnames <- paste0("q", as.character(qpred))

  if (l.ypc) {
    obs[
      ,
      rqsslo := fitted(rqss(
        l.ypc ~ qss(x, lambda = exp(llam.qpred[[1]])),
        tau = qpred[1],
        na.action = na.exclude,
        data = obs
      ))
    ]
    obs[
      ,
      rqssmed := fitted(rqss(
        l.ypc ~ qss(x, lambda = exp(llam.qpred[[2]])),
        tau = qpred[2],
        na.action = na.exclude,
        data = obs
      ))
    ]
    obs[
      ,
      rqsshi := fitted(rqss(
        l.ypc ~ qss(x, lambda = exp(llam.qpred[[3]])),
        tau = qpred[3],
        na.action = na.exclude,
        data = obs
      ))
    ]
    setnames(obs, c("rqsslo", "rqssmed", "rqsshi"), qnames)
    obs.fits <- melt(obs, id.vars = "x", measure.vars = qnames)
    obs.fits <- setnames(obs.fits, c("variable", "value"), c("qname", "fit"))
  } else {
    obs[
      ,
      rqsslo := fitted(rqss(
        y ~ qss(x, lambda = exp(llam.qpred[[1]])),
        tau = qpred[1],
        na.action = na.exclude,
        data = obs
      ))
    ]
    obs[
      ,
      rqssmed := fitted(rqss(
        y ~ qss(x, lambda = exp(llam.qpred[[2]])),
        tau = qpred[2],
        na.action = na.exclude,
        data = obs
      ))
    ]
    obs[
      ,
      rqsshi := fitted(rqss(
        y ~ qss(x, lambda = exp(llam.qpred[[3]])),
        tau = qpred[3],
        na.action = na.exclude,
        data = obs
      ))
    ]
    setnames(obs, c("rqsslo", "rqssmed", "rqsshi"), qnames)
    obs.fits <- melt(obs, id.vars = "x", measure.vars = qnames)
    obs.fits <- setnames(obs.fits, c("variable", "value"), c("qname", "fit"))
  }
  return(obs.fits)
}

# Internal Function
.fitobs.strat <- function(strat.split,
                          x.strat,
                          llam.qpred,
                          qpred,
                          l.ypc = FALSE) {
  rqsslo <- rqssmed <- rqsshi <- NULL
  qnames <- paste0("q", as.character(qpred))

  if (l.ypc) {
    for (i in seq_along(strat.split)) {
      strat.split[[i]][
        ,
        rqsslo := fitted(rqss(
          l.ypc ~ qss(x, lambda = exp(llam.qpred[[1]][[i]][[1]])),
          tau = qpred[1],
          na.action = na.exclude,
          data = strat.split[[i]]
        ))
      ]
      strat.split[[i]][
        ,
        rqssmed := fitted(rqss(
          l.ypc ~ qss(x, lambda = exp(llam.qpred[[2]][[i]][[1]])),
          tau = qpred[2],
          na.action = na.exclude,
          data = strat.split[[i]]
        ))
      ]
      strat.split[[i]][
        ,
        rqsshi := fitted(rqss(
          l.ypc ~ qss(x, lambda = exp(llam.qpred[[3]][[i]][[1]])),
          tau = qpred[3],
          na.action = na.exclude,
          data = strat.split[[i]]
        ))
      ]
    }
  } else {
    for (i in seq_along(strat.split)) {
      strat.split[[i]][
        ,
        rqsslo := fitted(rqss(
          y ~ qss(x, lambda = exp(llam.qpred[[1]][[i]][[1]])),
          tau = qpred[1],
          na.action = na.exclude,
          data = strat.split[[i]]
        ))
      ]
      strat.split[[i]][
        ,
        rqssmed := fitted(rqss(
          y ~ qss(x, lambda = exp(llam.qpred[[2]][[i]][[1]])),
          tau = qpred[2],
          na.action = na.exclude,
          data = strat.split[[i]]
        ))
      ]
      strat.split[[i]][
        ,
        rqsshi := fitted(rqss(
          y ~ qss(x, lambda = exp(llam.qpred[[3]][[i]][[1]])),
          tau = qpred[3],
          na.action = na.exclude,
          data = strat.split[[i]]
        ))
      ]
    }
  }
  strat.obs.fits <- rbindlist(strat.split)
  strat.obs.fits <- setnames(
    strat.obs.fits,
    c("rqsslo", "rqssmed", "rqsshi"),
    qnames
  )
  strat.obs.fits <- melt(
    strat.obs.fits,
    id.vars = x.strat,
    measure.vars = qnames
  )
  strat.obs.fits <- setnames(
    strat.obs.fits,
    c("variable", "value"),
    c("qname", "fit")
  )
}

# Internal Function
.fitsim <- function(sim,
                    llam.qpred,
                    span = NULL,
                    qpred,
                    qconf,
                    l.ypc = FALSE,
                    log = FALSE) {
  . <- list
  rqsslo <- rqssmed <- rqsshi <- y <- pred <- repl <- NULL
  qnames <- paste0("q", as.character(qpred))

  if (l.ypc) {
    if (log) {
      sim[,
        l.ypc := y +
          (fitted(loess(pred ~ x, span = span, na.action = na.exclude, .SD)) -
            pred),
        by = .(repl)
      ]
    } else {
      sim[,
        l.ypc := y *
          (fitted(loess(pred ~ x, span = span, na.action = na.exclude, .SD)) /
            pred),
        by = .(repl)
      ]
    }
    suppressWarnings(sim[,
      rqsslo := fitted(rqss(
        l.ypc ~ qss(x, lambda = exp(llam.qpred[[1]])),
        tau = qpred[1],
        na.action = na.exclude,
        .SD
      )),
      by = .(repl)
    ])
    suppressWarnings(sim[,
      rqssmed := fitted(rqss(
        l.ypc ~ qss(x, lambda = exp(llam.qpred[[2]])),
        tau = qpred[2],
        na.action = na.exclude,
        .SD
      )),
      by = .(repl)
    ])
    suppressWarnings(sim[,
      rqsshi := fitted(rqss(
        l.ypc ~ qss(x, lambda = exp(llam.qpred[[3]])),
        tau = qpred[3],
        na.action = na.exclude,
        .SD
      )),
      by = .(repl)
    ])
    setnames(sim, c("rqsslo", "rqssmed", "rqsshi"), qnames)
  } else {
    suppressWarnings(sim[,
      rqsslo := fitted(rqss(
        y ~ qss(x, lambda = exp(llam.qpred[[1]])),
        tau = qpred[1],
        na.action = na.exclude,
        .SD
      )),
      by = .(repl)
    ])
    suppressWarnings(sim[,
      rqssmed := fitted(rqss(
        y ~ qss(x, lambda = exp(llam.qpred[[2]])),
        tau = qpred[2],
        na.action = na.exclude,
        .SD
      )),
      by = .(repl)
    ])
    suppressWarnings(sim[,
      rqsshi := fitted(rqss(
        y ~ qss(x, lambda = exp(llam.qpred[[3]])),
        tau = qpred[3],
        na.action = na.exclude,
        .SD
      )),
      by = .(repl)
    ])
    setnames(sim, c("rqsslo", "rqssmed", "rqsshi"), qnames)
  }

  sim.lb <- sim[, lapply(.SD, quantile, probs = qconf[[1]]), by = "x"] # CI lb
  sim.lb <- setnames(
    melt(sim.lb, id.vars = "x", measure.vars = qnames),
    c("x", "qname", "fit.lb")
  ) # Wide to long

  sim.ub <- sim[, lapply(.SD, quantile, probs = qconf[[3]]), by = "x"] # CI ub
  sim.ub <- setnames(
    melt(sim.ub, id.vars = "x", measure.vars = qnames),
    c("x", "qname", "fit.ub")
  ) # Wide to long

  sim <- sim[, lapply(.SD, median, na.rm = TRUE), by = "x"] # Med fits
  sim <- setnames(
    melt(sim, id.vars = "x", measure.vars = qnames),
    c("x", "qname", "fit")
  ) # wide to long

  sim <- sim[sim.lb, on = c("x", "qname")]
  sim <- sim[sim.ub, on = c("x", "qname")]
}

# Internal Function
.fitsim.strat <- function(strat.split.sim,
                          x.strat,
                          llam.qpred,
                          span = NULL,
                          qpred,
                          qconf,
                          l.ypc = FALSE,
                          log = FALSE) {
  . <- list
  rqsslo <- rqssmed <- rqsshi <- y <- pred <- repl <- NULL
  qnames <- paste0("q", as.character(qpred))

  if (l.ypc) {
    if (log) {
      for (i in seq_along(strat.split.sim)) {
        strat.split.sim[[i]][,
          l.ypc := y +
            (fitted(loess(
              pred ~ x,
              span = span[[i]],
              na.action = na.exclude,
              .SD
            )) -
              pred),
          by = .(repl)
        ]

        suppressWarnings(strat.split.sim[[i]][,
          rqsslo := fitted(rqss(
            l.ypc ~ qss(x, lambda = exp(llam.qpred[[1]][[i]][[1]])),
            tau = qpred[1],
            na.action = na.exclude,
            .SD
          )),
          by = .(repl)
        ][, .(fit.lo = unlist(rqsslo))])

        suppressWarnings(strat.split.sim[[i]][,
          rqssmed := fitted(rqss(
            l.ypc ~ qss(x, lambda = exp(llam.qpred[[2]][[i]][[1]])),
            tau = qpred[2],
            na.action = na.exclude,
            .SD
          )),
          by = .(repl)
        ][, .(fit.med = unlist(rqssmed))])

        suppressWarnings(strat.split.sim[[i]][,
          rqsshi := fitted(rqss(
            l.ypc ~ qss(x, lambda = exp(llam.qpred[[3]][[i]][[1]])),
            tau = qpred[3],
            na.action = na.exclude,
            .SD
          )),
          by = .(repl)
        ][, .(fit.hi = unlist(rqsshi))])
      }
    } else {
      for (i in seq_along(strat.split.sim)) {
        strat.split.sim[[i]][,
          l.ypc := y *
            (fitted(loess(
              pred ~ x,
              span = span[[i]],
              na.action = na.exclude,
              .SD
            )) /
              pred),
          by = .(repl)
        ]

        suppressWarnings(strat.split.sim[[i]][,
          rqsslo := fitted(rqss(
            l.ypc ~ qss(x, lambda = exp(llam.qpred[[1]][[i]][[1]])),
            tau = qpred[1],
            na.action = na.exclude,
            .SD
          )),
          by = .(repl)
        ][, .(fit.lo = unlist(rqsslo))])

        suppressWarnings(strat.split.sim[[i]][,
          rqssmed := fitted(rqss(
            l.ypc ~ qss(x, lambda = exp(llam.qpred[[2]][[i]][[1]])),
            tau = qpred[2],
            na.action = na.exclude,
            .SD
          )),
          by = .(repl)
        ][, .(fit.med = unlist(rqssmed))])

        suppressWarnings(strat.split.sim[[i]][,
          rqsshi := fitted(rqss(
            l.ypc ~ qss(x, lambda = exp(llam.qpred[[3]][[i]][[1]])),
            tau = qpred[3],
            na.action = na.exclude,
            .SD
          )),
          by = .(repl)
        ][, .(fit.hi = unlist(rqsshi))])
      }
    }
  } else {
    for (i in seq_along(strat.split.sim)) {
      suppressWarnings(strat.split.sim[[i]][,
        rqsslo := fitted(rqss(
          y ~ qss(x, lambda = exp(llam.qpred[[1]][[i]][[1]])),
          tau = qpred[1],
          na.action = na.exclude,
          .SD
        )),
        by = .(repl)
      ][, .(fit.lo = unlist(rqsslo))])

      suppressWarnings(strat.split.sim[[i]][,
        rqssmed := fitted(rqss(
          y ~ qss(x, lambda = exp(llam.qpred[[2]][[i]][[1]])),
          tau = qpred[2],
          na.action = na.exclude,
          .SD
        )),
        by = .(repl)
      ][, .(fit.med = unlist(rqssmed))])

      suppressWarnings(strat.split.sim[[i]][,
        rqsshi := fitted(rqss(
          y ~ qss(x, lambda = exp(llam.qpred[[3]][[i]][[1]])),
          tau = qpred[3],
          na.action = na.exclude,
          .SD
        )),
        by = .(repl)
      ][, .(fit.hi = unlist(rqsshi))])
    }
  }

  sim <- rbindlist(strat.split.sim)
  setnames(sim, c("rqsslo", "rqssmed", "rqsshi"), qnames)

  sim.lb <- sim[,
    lapply(.SD, quantile, probs = qconf[[1]]),
    by = x.strat,
    .SDcols = qnames
  ]
  sim.lb <- setnames(
    melt(sim.lb, id.vars = x.strat, measure.vars = qnames),
    c("variable", "value"),
    c("qname", "fit.lb")
  )

  sim.ub <- sim[,
    lapply(.SD, quantile, probs = qconf[[3]]),
    by = x.strat,
    .SDcols = qnames
  ]
  sim.ub <- setnames(
    melt(sim.ub, id.vars = x.strat, measure.vars = qnames),
    c("variable", "value"),
    c("qname", "fit.ub")
  )

  sim <- sim[,
    lapply(.SD, median, na.rm = TRUE),
    by = x.strat,
    .SDcols = qnames
  ]
  sim <- setnames(
    melt(sim, id.vars = x.strat, measure.vars = qnames),
    c("variable", "value"),
    c("qname", "fit")
  )

  sim <- sim[sim.lb, on = c(x.strat, "qname")]
  sim <- sim[sim.ub, on = c(x.strat, "qname")]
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

# Internal function for optimizing loess fit
.autoloess <- function(fit, span = c(.1, .9), ...) {
  # compute loess fit which has span minimizes AIC_C
  # fit = loess fit; span parameter value doesn't matter
  # span = a two-value vector representing the minimum and maximum span values
  # Returns LOESS fit with span minimizing the AIC_C function

  stopifnot(inherits(fit, "loess")) # , length(span) == 2)

  # loss function in form to be used by optimize
  f <- function(span) pmxvpc:::.aicc.loess(update(fit, span = span))

  # find best loess according to loss function
  opt.fit <- update(fit, span = optimize(f, span)$minimum)
  opt.span <- optimize(f, span)$minimum
  return(list(fit = opt.fit, span = opt.span))
}

# Internal function for returning optimized span by strata
.getspan <- function(x) {
  span <- vector("list", length(x))
  for (i in seq_along(x)) {
    span[[i]] <- x[[i]]$span
  }
  names(span) <- names(x)
  return(span)
}

# Internal function for returning l.ypc fits by strata
.getfitted <- function(x) {
  fits <- vector("list", length(x))
  for (i in seq_along(x)) {
    fits[[i]] <- as.data.table(x[[i]]$loess[[1]]$fit$fitted)
    fits[[i]] <- setnames(fits[[i]], "fitted")
  }
  names(fits) <- names(x)
  return(fits)
}

.getfit <- function(x) {
  fit <- vector("list", length(x))
  for (i in seq_along(x)) {
    fit[[i]] <- x[[i]]$loess[[1]]$fit
  }
  names(fit) <- names(x)
  return(fit)
}
