test_that("cont vpc binless vpcstats are correct", {
  obs_data <- pmxvpc::obs_data
  sim_data <- pmxvpc::sim_data

  ## Subest MDV = 0
  obs_data <- obs_data[MDV == 0]
  sim_data <- sim_data[MDV == 0]

  vpc <- observed(obs_data, x = TIME, yobs = DV)
  vpc <- simulated(vpc, sim_data, ysim = DV)
  # binless()'s lambda optimiser lands on different values on different
  # machines, so pin the log-lambda that reproduces the stored reference
  # (5%, 50%, 95%). The reference file is unchanged.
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

  vpc <- observed(obs_data, x = TIME, y = DV)
  vpc <- simulated(vpc, sim_data, y = DV)
  vpc <- stratify(vpc, ~ GENDER + STUDY)
  # The reference was recorded (1.2.0) from binless() with its default
  # lambda search, the grid search of C6; the stored 1.1.0 reference came
  # from the old optimize() search and no lambda reproduced it. These are the
  # chosen log-lambdas (5%, 50%, 95%), checked to be the minimum of the
  # criterion on the search grid; pinned to full precision so that the test
  # checks the statistics, not the search.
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


  vpc <- observed(obs_cat_data, x = agemonths, y = zlencat)
  vpc <- simulated(vpc, sim_cat_data, y = DV)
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


  vpc <- observed(obs_cat_data, x = agemonths, y = zlencat)
  vpc <- simulated(vpc, sim_cat_data, y = DV)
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
  best <- pmxvpc:::.searchLlam(f, c(0, 7))
  expect_lte(f(best), min(vapply(grid, f, numeric(1))))
  # A smooth function between grid points: the refinement finds it.
  g <- function(v) (v - 2.321)^2
  expect_equal(pmxvpc:::.searchLlam(g, c(0, 7)), 2.321, tolerance = 1e-4)
  # The upper end of the interval is always on the grid.
  expect_equal(pmxvpc:::.searchLlam(function(v) -v, c(0, 0.12)), 0.12)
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
  qss <- quantreg::qss
  grid <- seq(0, 7, by = 0.05)
  taus <- c(q0.05 = 0.05, q0.5 = 0.5, q0.95 = 0.95)
  excess <- unlist(lapply(names(vpc$strat.split), function(st) {
    d <- data.frame(x = vpc$strat.split[[st]]$x, y = vpc$strat.split[[st]]$y)
    criterion <- function(llam, tau) {
      suppressWarnings(AIC(
        quantreg::rqss(y ~ qss(x, lambda = exp(llam)), tau = tau, data = d),
        k = -1
      ))
    }
    vapply(names(taus), function(q) {
      criterion(chosen[[q]][[st]], taus[[q]]) -
        min(vapply(grid, criterion, numeric(1), tau = taus[[q]]))
    }, numeric(1))
  }))
  expect_length(excess, 12)
  expect_lte(max(excess), 1e-6)
})

test_that("with optimize = FALSE no smoothing parameter is searched for", {
  # optimize() is the last step of every search; make it fail loudly. trace()
  # is used rather than local_mocked_bindings(), which needs testthat >= 3.1.7
  # (CI has an older one).
  suppressMessages(trace(
    "optimize",
    tracer = quote(stop("an optimiser ran")),
    where = asNamespace("pmxvpc"), print = FALSE
  ))
  withr::defer(suppressMessages(
    untrace("optimize", where = asNamespace("pmxvpc"))
  ))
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

# ---- censoring with prediction correction ----------------------------------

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
  # of the quantile smoothing spline fits; the fitted curves are evaluated at
  # every x.
  qss <- quantreg::qss
  fit <- function(x, y, llam, tau) {
    ok <- !is.na(y)
    f <- suppressWarnings(fitted(quantreg::rqss(
      y ~ qss(x, lambda = exp(llam)),
      tau = tau, data = data.frame(x = x[ok], y = y[ok])
    )))
    # the curve is evaluated at every x, also where the value was left out
    approx(x[ok], f, xout = x, rule = 2)$y
  }
  yobs <- ifelse(obs$DV < obs$LLOQ, NA, obs$DV)
  ysim <- ifelse(sim$DV < 6, NA, sim$DV)
  taus <- c(0.05, 0.5, 0.95)
  s <- as.data.frame(res$stats)
  for (q in seq_along(taus)) {
    sq <- s[s$qname == paste0("q", taus[q]), ]
    expect_equal(sq$x, obs$TIME)
    expect_false(anyNA(sq$y))
    expect_equal(sq$y, fit(obs$TIME, yobs, lambda[q], taus[q]), tolerance = 1e-6)
    simfits <- vapply(seq_len(nrep), function(r) {
      i <- sim$REP == r
      fit(sim$TIME[i], ysim[i], lambda[q], taus[q])
    }, numeric(n))
    expect_equal(sq$md, apply(simfits, 1, median, na.rm = TRUE), tolerance = 1e-6)
  }
})

# ---- Censoring in a binless VPC ----------------------------------------------

# Reference for a binless prediction corrected VPC with censoring, in base R and
# quantreg: the censored values are left out of the FIT only, and each
# replicate's fitted curve is then evaluated at every x of the group (the
# qss fit is piecewise linear between the knots, so linear interpolation over
# the fitted points is exact; outside the uncensored x range the end value is
# used).
.ref_curve_at_all_x <- function(x, y, llam, tau) {
  ok <- !is.na(y)
  qss <- quantreg::qss
  f <- suppressWarnings(fitted(quantreg::rqss(
    y ~ qss(x, lambda = exp(llam)),
    tau = tau, data = data.frame(x = x[ok], y = y[ok])
  )))
  o <- order(x[ok])
  approx(x[ok][o], f[o], xout = x, rule = 2, ties = mean)$y
}

test_that("binless pc with censoring: every fitted curve is evaluated at every x", {
  d <- sim_small(nid = 30, times = c(0.5, 1, 2, 4, 8, 12), nrep = 12, jitter = TRUE)
  od <- d$od
  sd <- d$sd
  nrep <- 12
  L <- 30
  llam <- c(2, 2, 2)
  qp <- c(0.05, 0.5, 0.95)
  v <- observed(od, x = TIME, yobs = DV) %>%
    simulated(sd, ysim = DV) %>%
    censoring(blq = DV < L, lloq = L) %>%
    predcorrect(pred = PRED) %>%
    binless(optimize = FALSE, lambda = llam, span = 0.5) %>%
    vpcstats(qpred = qp)

  # the data must contain censored records, or the test is vacuous
  expect_gt(sum(od$DV < L), 10)

  # Reference
  lp <- fitted(loess(PRED ~ TIME, data = od, span = 0.5))
  yo <- od$DV * lp / od$PRED
  yo[od$DV < L] <- NA
  ys <- sd$DV * rep(lp / od$PRED, nrep)
  ys[sd$DV < L] <- NA
  expect_gt(mean(is.na(ys)), 0.05)

  for (k in seq_along(qp)) {
    s <- v$stats[qname == paste0("q", qp[k])][match(od$TIME, x)]
    # nothing is NA: not at the censored records and not anywhere else
    expect_false(anyNA(s$y))
    expect_false(anyNA(s$lo))
    expect_false(anyNA(s$md))
    expect_false(anyNA(s$hi))
    # the observed curve
    expect_equal(s$y, .ref_curve_at_all_x(od$TIME, yo, llam[k], qp[k]),
      tolerance = binless_tol()
    )
    # the simulated interval: over all replicates, whether or not the
    # replicate's own value at that x was censored
    M <- sapply(seq_len(nrep), function(r) {
      i <- sd$REP == r
      .ref_curve_at_all_x(sd$TIME[i], ys[i], llam[k], qp[k])
    })
    ref <- t(apply(M, 1, quantile, c(0.05, 0.5, 0.95)))
    expect_equal(s$lo, ref[, 1], tolerance = binless_tol())
    expect_equal(s$md, ref[, 2], tolerance = binless_tol())
    expect_equal(s$hi, ref[, 3], tolerance = binless_tol())
  }
})

test_that("binless pc with censoring and stratification: no NA at censored records", {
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
  expect_false(anyNA(v$stats[, .(y, lo, md, hi)]))
  # every record of the data has a stats row in its stratum
  expect_equal(nrow(v$stats), 3 * nrow(od))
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
