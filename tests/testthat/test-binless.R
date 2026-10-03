test_that("cont vpc binless vpcstats are correct", {
  obs_data <- pmxvpc::obs_data
  sim_data <- pmxvpc::sim_data

  ## Subest MDV = 0
  obs_data <- obs_data[MDV == 0]
  sim_data <- sim_data[MDV == 0]

  vpc <- observed(obs_data, x = TIME, yobs = DV)
  vpc <- simulated(vpc, sim_data, ysim = DV)
  # binless()'s lambda optimiser landed on different values on different
  # machines, so pin the log-lambda of the stored reference (5%, 50%, 95%).
  # The reference was re-recorded (1.2.0) from the exact fits and checked
  # against an independent computation (each fit by quantreg::rq.fit.br(), as
  # exact_rqss()) to 7e-8.
  vpc <- binless(vpc, optimize = FALSE, lambda = c(1.55713, 2.674, 0.146))
  vpc <- suppressWarnings(vpcstats(vpc))

  location <- test_path("ref", "Binless", "stats.csv")

  stats <- fread(location, colClasses = c(qname = "factor"))

  # Dispatches to the data.table all.equal method; on failure, show what differs
  res <- data.table:::all.equal.data.table(
    vpc$stats, stats,
    tolerance = binless_ref_tol()
  )
  testthat::expect_true(isTRUE(res), info = paste(res, collapse = "; "))
})


test_that("cont vpc binless stratification vpcstats are correct", {
  obs_data <- pmxvpc::obs_data
  sim_data <- pmxvpc::sim_data

  ## Subest MDV = 0
  obs_data <- obs_data[MDV == 0]
  sim_data <- sim_data[MDV == 0]

  vpc <- observed(obs_data, x = TIME, yobs = DV)
  vpc <- simulated(vpc, sim_data, ysim = DV)
  vpc <- stratify(vpc, ~ GENDER + STUDY)
  # The log-lambdas (5%, 50%, 95%) are those the grid search of C6 chose in
  # 1.2.0 development before the fits were exact (the search now chooses
  # slightly different ones); pinned to full precision so that the test
  # checks the statistics, not the search. The reference was re-recorded from
  # the exact fits and checked against an independent computation (each fit
  # by quantreg::rq.fit.br(), as exact_rqss()) to 7e-8.
  lambda <- data.frame(
    "F.Study A" = c(1.9155271318312643, 2.2427707094976079, 0.53571671741070126),
    "M.Study A" = c(0.45000000000000001, 0.2265411457958795, 0),
    "F.Study B" = c(0.83128134353917393, 1.3675681457476236, 0.050000000000000003),
    "M.Study B" = c(0.050000000000000003, 1.3500000000000001, 0.03081061759453485),
    check.names = FALSE
  )
  vpc <- binless(vpc, optimize = FALSE, lambda = lambda)
  vpc <- suppressWarnings(vpcstats(vpc))

  location <- test_path("ref", "Binless", "strat_stats.csv")

  stats <- fread(location, colClasses = c(qname = "factor"))

  res <- data.table:::all.equal.data.table(
    vpc$stats, stats,
    tolerance = binless_ref_tol()
  )
  testthat::expect_true(isTRUE(res), info = paste(res, collapse = "; "))
})

test_that("cat vpc binless vpcstats are correct", {
  obs_cat_data <- pmxvpc::obs_cat_data
  sim_cat_data <- pmxvpc::sim_cat_data


  vpc <- observed(obs_cat_data, x = agemonths, yobs = zlencat)
  vpc <- simulated(vpc, sim_cat_data, ysim = DV)
  vpc <- binless(vpc)
  vpc <- suppressWarnings(vpcstats(vpc, vpc.type = "categorical"))

  location <- test_path("ref", "Binless", "cat_stats.csv")

  stats <- fread(location, colClasses = c(pname = "factor"))
  setkeyv(stats, c("x"))


  # Check for equality, dispatches to data.table::all.equal method
  testthat::expect_identical(
    all.equal(vpc$stats, stats),
    TRUE
  )
})


test_that("cat vpc binless stratification vpcstats are correct", {
  obs_cat_data <- pmxvpc::obs_cat_data
  sim_cat_data <- pmxvpc::sim_cat_data


  vpc <- observed(obs_cat_data, x = agemonths, yobs = zlencat)
  vpc <- simulated(vpc, sim_cat_data, ysim = DV)
  vpc <- stratify(vpc, ~Country_ID_code)
  vpc <- binless(vpc)
  vpc <- suppressWarnings(vpcstats(vpc, vpc.type = "categorical"))

  location <- test_path("ref", "Binless", "cat_strat_stats.csv")

  stats <- fread(location, colClasses = c(pname = "factor"))
  setkeyv(stats, c(names(vpc$strat), "x"))


  # Check for equality, dispatches to data.table::all.equal method
  testthat::expect_identical(all.equal(vpc$stats, stats), TRUE)
})

# ---- smoothing-parameter searches (C6, C8) ----------------------------------

# Bundled observations with a PRED column, and the first `nrep` replicates.
bl_obs <- function() {
  obs <- data.table::copy(pmxvpc::obs_data)[MDV == 0]
  obs$PRED <- pmxvpc::sim_data[MDV == 0 & REP == 1, PRED]
  obs
}
bl_sim <- function(nrep = 3) {
  data.table::copy(pmxvpc::sim_data)[MDV == 0 & REP <= nrep]
}

test_that("the grid search returns the best grid point unless the local refinement beats it", {
  # A jagged function: a parabola with minimum at 2.3 plus a sawtooth of
  # period 0.1, whose teeth trap a local search.
  f <- function(v) (v - 2.3)^2 + 0.2 * ((v * 10) %% 1)
  grid <- seq(0, 7, by = 0.05)
  best <- pmxvpc:::.searchGrid(f, c(0, 7), by = 0.05)
  expect_lte(f(best), min(vapply(grid, f, numeric(1))))
  # A smooth function between grid points: the refinement finds it.
  g <- function(v) (v - 2.321)^2
  expect_equal(pmxvpc:::.searchGrid(g, c(0, 7), by = 0.05), 2.321, tolerance = 1e-4)
  # The upper end of the interval is always on the grid.
  expect_equal(pmxvpc:::.searchGrid(function(v) -v, c(0, 0.12), by = 0.05), 0.12)
})

test_that("the log-lambda search takes the start of the lowest step on its grid, from the top down to the first unusable value", {
  # A step function (as the SIC: the fit is the same over a range of
  # lambda): lowest on [2.02, 2.47), with rounding noise inside the step.
  f <- function(v) {
    if (v >= 2.02 && v < 2.47) 1 + 1e-13 * sin(100 * v) else 2 + floor(abs(v - 2.2) * 4)
  }
  s <- pmxvpc:::.searchLlam(f, c(0, 7))
  expect_equal(s$llam, 2.05)
  expect_false(s$upper)
  expect_false(s$below)
  # Values are computed from the upper end down and not below the first Inf.
  seen <- numeric()
  h <- function(v) {
    seen <<- c(seen, v)
    if (v < 3) Inf else v
  }
  s <- pmxvpc:::.searchLlam(h, c(0, 7))
  expect_equal(s$llam, 3)
  expect_true(s$below)
  expect_equal(min(seen), 2.95)
  # The upper end of the interval is always on the grid.
  s <- pmxvpc:::.searchLlam(function(v) -v, c(0, 0.12))
  expect_equal(s$llam, 0.12)
  expect_true(s$upper)
  # Nothing usable: NA.
  expect_true(is.na(pmxvpc:::.searchLlam(function(v) Inf, c(0, 1))$llam))
})

test_that("binless() chooses the LOESS span at the minimum of AICc on a grid", {
  obs <- bl_obs()
  vpc <- suppressWarnings(
    observed(obs, x = TIME, yobs = DV) %>%
      simulated(bl_sim(), ysim = DV) %>%
      predcorrect(pred = PRED) %>%
      binless(optimize = FALSE, lambda = c(2, 2, 2)) %>%
      vpcstats()
  )
  d <- data.frame(x = obs$TIME, pred = obs$PRED)
  aicc <- function(span) {
    suppressWarnings(pmxvpc:::.aicc.loess(loess(pred ~ x, data = d, span = span)))
  }
  grid <- seq(0.1, 0.9, by = 0.01)
  expect_lte(aicc(vpc$span), min(vapply(grid, aicc, numeric(1))) + 1e-9)
})

test_that("stratified binless chooses each stratum's lambda at the minimum of its criterion", {
  obs <- data.table::copy(pmxvpc::obs_data)[MDV == 0]
  vpc <- observed(obs, x = TIME, yobs = DV) %>%
    simulated(bl_sim(), ysim = DV) %>%
    stratify(~ GENDER + STUDY)
  chosen <- suppressWarnings(vpcstats(binless(vpc)))$llam.qpred
  taus <- c(q0.05 = 0.05, q0.5 = 0.5, q0.95 = 0.95)
  excess <- unlist(lapply(names(vpc$strat.split), function(st) {
    d <- vpc$strat.split[[st]]
    # The criterion as binless() computes it: the search is tested here, the
    # criterion (the SIC of the exact fit) in test-binless-exact.R.
    criterion <- function(llam, tau) {
      pmxvpc:::.llamCriterion(llam, tau, d$x, d$y)
    }
    vapply(names(taus), function(q) {
      criterion(chosen[[q]][[st]], taus[[q]]) -
        llam_search_min(function(l) criterion(l, taus[[q]]), d$x)
    }, numeric(1))
  }))
  expect_length(excess, 12)
  expect_lte(max(excess), 1e-6)
})

test_that("with optimize = FALSE no lambda is searched for, nor a LOESS span that is given", {
  # optimize() is the last step of the span search, .searchLlam() the
  # lambda search; make them fail loudly. trace() is used rather than
  # local_mocked_bindings(), which needs testthat >= 3.1.7 (CI has an older
  # one).
  for (fn in c("optimize", ".searchLlam")) {
    suppressMessages(trace(
      fn,
      tracer = quote(stop("an optimiser ran")),
      where = asNamespace("pmxvpc"), print = FALSE
    ))
  }
  withr::defer(suppressMessages({
    untrace("optimize", where = asNamespace("pmxvpc"))
    untrace(".searchLlam", where = asNamespace("pmxvpc"))
  }))
  base <- observed(bl_obs(), x = TIME, yobs = DV) %>%
    simulated(bl_sim(), ysim = DV)
  # The trace is active: with optimize = TRUE the search does run.
  expect_error(
    suppressWarnings(base %>% binless(optimize = TRUE) %>% vpcstats()),
    "an optimiser ran"
  )
  expect_no_error(suppressWarnings(
    base %>% binless(optimize = FALSE, lambda = c(2, 3, 2)) %>% vpcstats()
  ))
  # With LOESS correction and a given span, the span is not searched either.
  expect_no_error(suppressWarnings(
    base %>%
      predcorrect(pred = PRED) %>%
      binless(optimize = FALSE, lambda = c(2, 3, 2), span = 0.6) %>%
      vpcstats()
  ))
  # With BLQ: the smoothing of the proportion BLQ (ML in mgcv) searches
  # no lambda either.
  expect_no_error(suppressWarnings(
    base %>%
      censoring(blq = DV < 2, lloq = 2) %>%
      binless(optimize = FALSE, lambda = c(2, 3, 2)) %>%
      vpcstats()
  ))
})

test_that("a per-stratum span applies to the LOESS fit of its own stratum", {
  d <- sim_small(nid = 40, times = c(0.5, 1, 2, 4, 8, 12), nrep = 3, jitter = TRUE)
  od <- d$od
  span <- c(A = 0.3, B = 0.9)
  v <- observed(od, x = TIME, yobs = DV) %>%
    simulated(d$sd, ysim = DV) %>%
    stratify(~GRP) %>%
    predcorrect(pred = PRED) %>%
    binless(optimize = FALSE, lambda = c(2, 2, 2), span = unname(span)) %>%
    vpcstats()
  expect_identical(names(v$strat.split), names(span))
  lp <- function(g, s) fitted(loess(PRED ~ TIME, data = od[GRP == g], span = s))
  for (g in names(span)) {
    i <- od$GRP == g
    expect_equal(v$obs$l.ypc[i], od$DV[i] * lp(g, span[[g]]) / od$PRED[i], tolerance = 1e-10)
  }
  # not vacuous: stratum B's span changes its correction
  expect_false(isTRUE(all.equal(lp("B", 0.9), lp("B", 0.3))))
})

test_that("span needs predcorrect() before binless(); without span, either order works", {
  base <- observed(bl_obs(), x = TIME, yobs = DV) %>%
    simulated(bl_sim(), ysim = DV)
  expect_error(base %>% binless(span = 0.6), "use predcorrect\\(\\) before binless\\(\\)")
  run <- function(o) {
    suppressWarnings(vpcstats(o))$stats
  }
  expect_equal(
    run(base %>% binless(optimize = FALSE, lambda = c(2, 2, 2)) %>% predcorrect(pred = PRED)),
    run(base %>% predcorrect(pred = PRED) %>% binless(optimize = FALSE, lambda = c(2, 2, 2)))
  )
})

# ---- user lambda with stratification (C13) ----------------------------------

bl_strat <- function() {
  obs <- data.table::copy(pmxvpc::obs_data)[MDV == 0]
  observed(obs, x = TIME, yobs = DV) %>%
    simulated(bl_sim(), ysim = DV) %>%
    stratify(~GENDER)
}

test_that("stratified user lambda: columns named variable_level, or one vector for every stratum", {
  run <- function(lambda) {
    suppressWarnings(
      binless(bl_strat(), optimize = FALSE, lambda = lambda) %>% vpcstats()
    )$stats
  }
  by_level <- run(data.frame(M = c(3, 5, 2), F = c(1, 3, 4)))
  # The variable_level names of the earlier documentation still work.
  expect_equal(run(data.frame(GENDER_M = c(3, 5, 2), GENDER_F = c(1, 3, 4))), by_level)
  # One vector for every stratum equals a data frame with that vector twice.
  expect_equal(
    run(c(2, 3, 2)),
    run(data.frame(F = c(2, 3, 2), M = c(2, 3, 2)))
  )
})

test_that("stratified user lambda that does not name every stratum is an error", {
  expect_error(
    suppressWarnings(
      binless(bl_strat(), optimize = FALSE, lambda = data.frame(F = c(1, 3, 4), X = c(3, 5, 2))) %>%
        vpcstats()
    ),
    "M"
  )
  expect_error(
    suppressWarnings(
      binless(bl_strat(), optimize = FALSE, lambda = data.frame(F = c(1, 3), M = c(3, 5))) %>%
        vpcstats()
    ),
    "3 rows|one row per percentile"
  )
})

test_that("binless() needs x to take at least three distinct values, overall and in every stratum", {
  # The quantile smoothing spline penalises changes of slope, which takes three
  # distinct x; with two, quantreg::rqss() failed with "invalid class
  # 'matrix.csr' object".
  run <- function(od, sd, strat = NULL) {
    vpc <- observed(od, x = TIME, yobs = DV) %>% simulated(sd, ysim = DV)
    if (!is.null(strat)) vpc <- stratify(vpc, strat)
    binless(vpc, optimize = FALSE, lambda = c(2, 2, 2)) %>% vpcstats()
  }
  d <- sim_small(nid = 10, times = c(1, 2), nrep = 3)
  expect_error(run(d$od, d$sd), "at least three distinct values, but x takes 2")

  # Stratum B has two distinct x, stratum A three.
  d <- sim_small(nid = 10, times = c(1, 2, 4), nrep = 3)
  keep <- !(d$od$GRP == "B" & d$od$TIME == 4)
  expect_error(
    run(d$od[keep], d$sd[rep(keep, 3)], ~GRP),
    "at least three distinct values in every stratum, but x takes 2 in stratum B"
  )
  # Three distinct x are enough.
  expect_no_error(run(d$od, d$sd, ~GRP))

  # A curve whose uncensored values (non-missing y) take fewer than three
  # distinct x has no fit: NA at every x, not an error.
  expect_equal(
    pmxvpc:::.rqssFitted(c(1, 1, 2, 2, 3, 3), c(1, 2, 3, 4, NA, NA), 2, 0.5),
    rep(NA_real_, 6)
  )
})

# ---- censoring with prediction correction ----------------------------------

# Reference for a binless prediction corrected VPC with censoring, in base R and
# quantreg: the censored values are left out of the fit (the exact solution of
# rqss()'s LP, exact_rqss()), and the fitted curve is then evaluated at every
# x inside the x range of the values fitted (the qss fit is piecewise linear
# between its knots, so linear interpolation over the fitted points is exact
# there). Outside that range there is no curve: NA. Where the LP has several
# solutions (with tied x), binless() may settle on another one than the
# simplex method: it must then be as good (the same objective), and is used.
.ref_curve_at_all_x <- function(x, y, llam, tau, xout = x) {
  ok <- !is.na(y)
  ref <- exact_rqss(x[ok], y[ok], llam, tau)
  f <- ref$fit
  own <- pmxvpc:::.rqssFitted(x[ok], y[ok], llam, tau)
  if (max(abs(own - f)) > 1e-6) {
    expect_lte(rqss_objective(x[ok], y[ok], own, llam, tau), ref$objective * (1 + 1e-9))
    f <- own
  }
  o <- order(x[ok])
  approx(x[ok][o], f[o], xout = xout, rule = 1, ties = mean)$y
}

# The simulated interval at each x (row of M, one column per replicate, NA
# where the replicate has no curve): quantiles over the replicates that have
# a curve there, NA where fewer than min(20, number of replicates) do.
.ref_interval <- function(M, probs = c(0.05, 0.5, 0.95)) {
  nmin <- min(20, ncol(M))
  t(apply(M, 1, function(v) {
    v <- v[!is.na(v)]
    if (length(v) < nmin) {
      rep(NA_real_, length(probs))
    } else {
      quantile(v, probs, names = FALSE)
    }
  }))
}

test_that("binless with prediction correction removes censored values before fitting, as PsN", {
  # PRED is linear in TIME, so its LOESS fit is PRED itself and the corrected
  # value l.ypc equals DV: the fits can be computed directly from DV.
  n <- 20
  nrep <- 5
  obs <- data.table::data.table(
    TIME = seq_len(n),
    PRED = seq_len(n) + 10,
    DV = 5 + (seq_len(n) * 7) %% 11 - 2 * (seq_len(n) %% 3 == 0),
    LLOQ = 6
  )
  sim <- data.table::data.table(
    REP = rep(seq_len(nrep), each = n),
    TIME = rep(obs$TIME, nrep),
    DV = 4 + (seq_len(n * nrep) * 5) %% 9 + 0.1 * rep(seq_len(nrep), each = n)
  )
  lambda <- c(1, 2, 1)
  res <- suppressWarnings(
    observed(obs, x = TIME, yobs = DV) %>%
      simulated(sim, ysim = DV) %>%
      censoring(blq = DV < LLOQ, lloq = LLOQ) %>%
      predcorrect(pred = PRED) %>%
      binless(optimize = FALSE, lambda = lambda, span = 0.75) %>%
      vpcstats()
  )

  # Independent computation: censored observed values (DV < LLOQ) and
  # censored simulated values (each against its own row's LLOQ) are left out
  # of the quantile smoothing spline fits; each fitted curve is evaluated at
  # every x inside the x range of its uncensored values.
  yobs <- ifelse(obs$DV < obs$LLOQ, NA, obs$DV)
  ysim <- ifelse(sim$DV < 6, NA, sim$DV)
  # not vacuous: the first or last x of some replicate is censored
  ends <- sim$TIME %in% range(obs$TIME)
  expect_true(any(is.na(ysim[ends])))
  taus <- c(0.05, 0.5, 0.95)
  s <- as.data.frame(res$stats)
  for (q in seq_along(taus)) {
    sq <- s[s$qname == paste0("q", taus[q]), ]
    expect_equal(sq$x, obs$TIME)
    expect_false(anyNA(sq$y))
    expect_equal(
      sq$y, .ref_curve_at_all_x(obs$TIME, yobs, lambda[q], taus[q]),
      tolerance = 1e-6
    )
    simfits <- vapply(seq_len(nrep), function(r) {
      i <- sim$REP == r
      .ref_curve_at_all_x(sim$TIME[i], ysim[i], lambda[q], taus[q])
    }, numeric(n))
    # fewer than 20 replicates: the interval needs every replicate's curve
    expect_equal(sq$md, .ref_interval(simfits)[, 2], tolerance = 1e-6)
  }
})

# ---- Censoring in a binless VPC ----------------------------------------------

# A binless prediction corrected VPC with censoring of the small data, and its
# reference: the observed curve and every replicate's curve at the unique x,
# NA outside each curve's uncensored x range (no curve there), and the
# simulated interval over the replicates with a curve at that x. Returns the
# number of replicates with a curve at each unique x, for the checks that the
# data exercise the rule.
.check_pc_cens <- function(d, nrep, L, span, llam = c(2, 2, 2)) {
  od <- d$od
  sd <- d$sd
  qp <- c(0.05, 0.5, 0.95)
  v <- observed(od, x = TIME, yobs = DV) %>%
    simulated(sd, ysim = DV) %>%
    censoring(blq = DV < L, lloq = L) %>%
    predcorrect(pred = PRED) %>%
    binless(optimize = FALSE, lambda = llam, span = span) %>%
    vpcstats(qpred = qp)

  lp <- fitted(loess(PRED ~ TIME, data = od, span = span))
  yo <- od$DV * lp / od$PRED
  yo[od$DV < L] <- NA
  ys <- sd$DV * rep(lp / od$PRED, nrep)
  ys[sd$DV < L] <- NA
  ux <- sort(unique(od$TIME))
  obsrange <- range(od$TIME[!is.na(yo)])

  for (k in seq_along(qp)) {
    s <- v$stats[qname == paste0("q", qp[k])][order(x)]
    expect_equal(s$x, ux)
    # the observed curve: NA exactly outside the uncensored observed range
    expect_equal(is.na(s$y), ux < obsrange[1] | ux > obsrange[2])
    expect_equal(s$y, .ref_curve_at_all_x(od$TIME, yo, llam[k], qp[k], xout = ux),
      tolerance = binless_tol()
    )
    M <- sapply(seq_len(nrep), function(r) {
      i <- sd$REP == r
      .ref_curve_at_all_x(sd$TIME[i], ys[i], llam[k], qp[k], xout = ux)
    })
    ref <- .ref_interval(M)
    expect_equal(s$lo, ref[, 1], tolerance = binless_tol())
    expect_equal(s$md, ref[, 2], tolerance = binless_tol())
    expect_equal(s$hi, ref[, 3], tolerance = binless_tol())
  }
  # replicates with a curve at each x (the same for every percentile)
  rowSums(!is.na(M))
}

test_that("binless pc with censoring: no curve outside a curve's uncensored x range", {
  # 30 replicates: the interval needs 20 of them
  d <- sim_small(nid = 30, times = c(0.5, 1, 2, 4, 8, 12), nrep = 30, jitter = TRUE)
  n <- .check_pc_cens(d, nrep = 30, L = 35, span = 0.5)
  # not vacuous: the observed curve ends early (checked above), and there are
  # x where some but fewer than 20 replicates have a curve (NA), and x where
  # 20 or more but not all do (computed over those)
  expect_true(max(d$od$TIME[d$od$DV >= 35]) < max(d$od$TIME))
  expect_true(any(n > 0 & n < 20))
  expect_true(any(n >= 20 & n < 30))

  # 12 replicates: the interval needs all of them
  d <- sim_small(nid = 30, times = c(0.5, 1, 2, 4, 8, 12), nrep = 12, jitter = TRUE)
  n <- .check_pc_cens(d, nrep = 12, L = 30, span = 0.5)
  expect_true(any(n > 0 & n < 12))
})

test_that("binless pc with censoring: the interval counts replicates, not records, at a tied x", {
  # Nominal times: 30 records of every replicate share each x. At TIME 12,
  # 10 replicates have uncensored values (300 records): too few replicates.
  d <- sim_small(nid = 30, times = c(0.5, 1, 2, 4, 8, 12), nrep = 30)
  n <- .check_pc_cens(d, nrep = 30, L = 40, span = 1)
  expect_equal(unname(n), c(30, 30, 30, 30, 30, 10))
})

test_that("vpcplot() leaves out the x without a binless curve, without a ggplot2 warning", {
  d <- sim_small(nid = 30, times = c(0.5, 1, 2, 4, 8, 12), nrep = 12, jitter = TRUE)
  v <- observed(d$od, x = TIME, yobs = DV) %>%
    simulated(d$sd, ysim = DV) %>%
    censoring(blq = DV < 30, lloq = 30) %>%
    predcorrect(pred = PRED) %>%
    binless(optimize = FALSE, lambda = c(2, 2, 2), span = 0.5) %>%
    vpcstats()
  # not vacuous: there are such x
  expect_true(anyNA(v$stats$y) && anyNA(v$stats$md))
  p <- vpcplot(v)
  # (ggplot2 warns about NA rows when it draws the layers)
  expect_no_warning(ggplot2::ggplotGrob(p))
})

test_that("binless pc with censoring and stratification: curves end where each stratum's uncensored data end", {
  d <- sim_small(nid = 40, times = c(1, 2, 4, 8, 12), nrep = 8, jitter = TRUE)
  od <- d$od
  sd <- d$sd
  L <- 25
  v <- observed(od, x = TIME, yobs = DV) %>%
    simulated(sd, ysim = DV) %>%
    censoring(blq = DV < L, lloq = L) %>%
    stratify(~GRP) %>%
    predcorrect(pred = PRED) %>%
    binless(optimize = FALSE, lambda = c(2, 2, 2), span = 0.6) %>%
    vpcstats()
  expect_gt(sum(od$DV < L), 5)
  # every record of the data has a stats row in its stratum
  expect_equal(nrow(v$stats), 3 * nrow(od))
  for (g in c("A", "B")) {
    s <- v$stats[GRP == g]
    # the observed curves exist exactly inside the stratum's uncensored range
    r <- range(od[GRP == g & DV >= L]$TIME)
    expect_equal(is.na(s$y), s$x < r[1] | s$x > r[2])
    # with 8 replicates, the interval needs the curves of all 8: it exists
    # exactly where x is inside every replicate's uncensored range there
    rr <- sd[GRP == g & DV >= L, .(lo = min(TIME), hi = max(TIME)), by = REP]
    expect_equal(nrow(rr), 8)
    inall <- s$x >= max(rr$lo) & s$x <= min(rr$hi)
    expect_equal(is.na(s$md), !inall)
    expect_equal(is.na(s$lo), !inall)
    expect_equal(is.na(s$hi), !inall)
  }
  # not vacuous: in stratum A the curves end before the last x
  expect_true(any(is.na(v$stats[GRP == "A"]$y)))
  expect_true(any(is.na(v$stats[GRP == "A"]$md) & !is.na(v$stats[GRP == "A"]$y)))
})

test_that("binless without pc: censored records are still fitted and reported where above the LLOQ", {
  d <- sim_small(nid = 30, times = c(0.5, 1, 2, 4, 8, 12), nrep = 8, jitter = TRUE)
  od <- d$od
  L <- 30
  v <- observed(od, x = TIME, yobs = DV) %>%
    simulated(d$sd, ysim = DV) %>%
    censoring(blq = DV < L, lloq = L) %>%
    binless(optimize = FALSE, lambda = c(2, 2, 2)) %>%
    vpcstats()
  s <- v$stats
  expect_equal(nrow(s), 3 * nrow(od))
  # the blanking rule: nothing at or below the LLOQ, something above it
  expect_true(all(c(s$y, s$lo, s$md, s$hi) > L, na.rm = TRUE))
  expect_true(any(is.na(s$y)))
  expect_true(any(!is.na(s$y)))
})

test_that("binless blanks against the strictest LLOQ at an x, not the median one", {
  d <- sim_small(nid = 40, nrep = 10)
  od <- d$od
  od[, LLOQ := ifelse(GRP == "A", 40, 10)]
  v <- observed(od, x = TIME, yobs = DV) %>%
    simulated(d$sd, ysim = DV) %>%
    censoring(blq = DV < LLOQ, lloq = LLOQ) %>%
    binless(optimize = FALSE, lambda = c(1, 2, 1)) %>%
    vpcstats()
  s <- v$stats
  # Half of the records at every x have LLOQ 40, half 10: the limit used is 40
  # (the median of the two would be 25), as for a binned VPC.
  expect_true(all(s$lloq == 40))
  expect_true(all(c(s$y, s$lo, s$md, s$hi) > 40, na.rm = TRUE))
  # not vacuous: some values lie between the two limits and must be blanked
  fits <- v$rqss.obs.fits
  expect_true(any(fits$fit > 10 & fits$fit <= 40))
  expect_true(any(is.na(s$y)))
})

# ---- The proportion below the LLOQ in a binless VPC (pctblq) ----------------

# Reference: the proportion BLQ of one curve (the observed data, or one
# replicate) at the unique x, in %: a binomial GAM of the 0/1 indicator on x
# with a cubic regression spline of min(10, number of unique x) knots and the
# smoothing parameter chosen by marginal likelihood (ML). An indicator
# without variation is that
# constant.
.ref_blq_curve <- function(x, blq, xout) {
  b <- as.numeric(blq)
  if (length(unique(b)) == 1) {
    return(rep(100 * b[1], length(xout)))
  }
  g <- mgcv::gam(b ~ s(x, bs = "cr", k = min(10, length(unique(x)))),
    family = stats::binomial, method = "ML", data = data.frame(x = x, b = b)
  )
  100 * as.numeric(predict(g, newdata = data.frame(x = xout), type = "response"))
}

# The observed curve and the simulated median and 90% interval over the
# replicates (one curve per replicate) at the sorted unique x.
.ref_pctblq <- function(x, obsblq, simblq, rep) {
  ux <- sort(unique(x))
  M <- sapply(sort(unique(rep)), function(r) .ref_blq_curve(x, simblq[rep == r], ux))
  q <- t(apply(M, 1, quantile, c(0.05, 0.5, 0.95), names = FALSE))
  data.frame(x = ux, y = .ref_blq_curve(x, obsblq, ux), lo = q[, 1], md = q[, 2], hi = q[, 3])
}

test_that("binless pctblq is the smoothed proportion BLQ at x in %, observed and simulated", {
  d <- sim_small(nid = 40, nrep = 10)
  od <- d$od
  sd <- d$sd
  L <- 40
  v <- observed(od, x = TIME, yobs = DV) %>%
    simulated(sd, ysim = DV) %>%
    censoring(blq = DV < L, lloq = L) %>%
    binless(optimize = FALSE, lambda = c(1, 2, 1)) %>%
    vpcstats()
  p <- as.data.frame(v$pctblq)
  ref <- .ref_pctblq(od$TIME, od$DV < L, sd$DV < L, sd$REP)
  expect_equal(p[, c("x", "y", "lo", "md", "hi")], ref, tolerance = 1e-6)
  expect_true(all(unlist(p[, c("y", "lo", "md", "hi")]) >= 0))
  expect_true(all(unlist(p[, c("y", "lo", "md", "hi")]) <= 100))
  # A smoothed proportion at x, not a cumulative fraction: close to the raw
  # observed percentage BLQ at each of the six times (40 records each), which
  # rises from 0 to over 90%.
  raw <- od[, .(pct = 100 * mean(DV < L)), keyby = TIME]$pct
  expect_gt(max(raw), 90)
  expect_lt(max(abs(p$y - raw)), 10)
})

test_that("binless pctblq per stratum, with prediction correction, and without observed BLQ in a stratum", {
  d <- sim_small(nid = 40, times = c(0.5, 1, 2, 4, 8, 12), nrep = 10, jitter = TRUE)
  od <- d$od
  sd <- d$sd
  # Stratum B (twice the PRED of A) has no observed value below 12.
  L <- 12
  expect_equal(sum(od[GRP == "B"]$DV < L), 0)
  expect_gt(sum(od[GRP == "A"]$DV < L), 0)
  expect_gt(sum(sd[GRP == "B"]$DV < L), 0)
  w <- character()
  v <- withCallingHandlers(
    observed(od, x = TIME, yobs = DV) %>%
      simulated(sd, ysim = DV) %>%
      censoring(blq = DV < L, lloq = L) %>%
      stratify(~GRP) %>%
      predcorrect(pred = PRED) %>%
      binless(optimize = FALSE, lambda = c(2, 2, 2), span = 0.6) %>%
      vpcstats(),
    warning = function(cnd) {
      w <<- c(w, conditionMessage(cnd))
      invokeRestart("muffleWarning")
    }
  )
  # Stratum B has replicates with one or two BLQ values, where a GAM smoothed
  # by REML does not converge (mgcv warns); by ML it does.
  expect_false(any(grepl("convergence|step failure", w)))
  p <- as.data.frame(v$pctblq)
  for (g in c("A", "B")) {
    i <- od$GRP == g
    is <- sd$GRP == g
    ref <- .ref_pctblq(od$TIME[i], od$DV[i] < L, sd$DV[is] < L, sd$REP[is])
    pg <- p[p$GRP == g, ]
    expect_equal(pg[, c("x", "y", "lo", "md", "hi")], ref, tolerance = 1e-6, ignore_attr = TRUE)
  }
  expect_true(all(p$y[p$GRP == "B"] == 0))
  expect_true(any(p$hi[p$GRP == "B"] > 0))
})
