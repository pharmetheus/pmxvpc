# How binless() chooses log-lambda: the complexity (edf) of a fit in its
# criterion, the fits the criterion may choose, and the search interval. The
# expectations are computed independently: the fits by exact_rqss()
# (helper-exact-rqss.R), the kinks of a curve from its values.

# Bundled observed data: one record per x, x in hours.
lam_obs <- function() {
  data.table::copy(pmxvpc::obs_data)[MDV == 0]
}

# ---- The edf: the number of kinks of the exact fit + 2 ----------------------

test_that("the edf of the criterion is the number of kinks + 2, as the count of interpolated points on general-position data", {
  o <- lam_obs()
  x <- o$TIME
  y <- o$DV
  for (k in list(c(0.05, -1), c(0.05, 3), c(0.5, 0.5), c(0.5, 5), c(0.95, -3), c(0.95, 2))) {
    tau <- k[1]
    llam <- k[2]
    ref <- exact_rqss(x, y, llam, tau)
    # one record per x and continuous DV: the interpolated points of the
    # exact fit are its kinks + 2
    expect_equal(ref$edf, ref$interpolated)
    expect_equal(pmxvpc:::.rqssExact(x, y, llam, tau)$edf, ref$edf)
    expect_equal(pmxvpc:::.llamCriterion(llam, tau, x, y), ref$sic, tolerance = 1e-9)
  }
})

test_that("the criterion does not depend on the unit of the DV", {
  o <- lam_obs()
  x <- o$TIME
  y <- o$DV
  n <- length(y)
  for (tau in c(0.05, 0.5, 0.95)) {
    for (llam in c(-2, 1, 4)) {
      base <- pmxvpc:::.rqssExact(x, y, llam, tau)
      for (c in c(1e-6, 1e-3, 1e3, 1e6)) {
        # y -> c y gives the curve c g at the same lambda: the same kinks, and
        # the SIC shifted by 2 n log(c)
        s <- pmxvpc:::.rqssExact(x, c * y, llam, tau)
        expect_equal(s$edf, base$edf, label = sprintf("edf, DV x %g, tau %g, llam %g", c, tau, llam))
        expect_equal(s$sic - 2 * n * log(c), base$sic, tolerance = 1e-9)
      }
    }
  }
})

test_that("tied placeholders (BLQ stored as 0) do not count in the edf", {
  set.seed(11)
  n <- 200
  x <- runif(n, 0.1, 24)
  y <- 100 * exp(-0.2 * x) * exp(rnorm(n, 0, 0.3))
  y[y < 5] <- 0
  expect_gt(sum(y == 0), 20)
  for (k in list(c(0.05, 2), c(0.5, 3), c(0.05, 1))) {
    tau <- k[1]
    llam <- k[2]
    ref <- exact_rqss(x, y, llam, tau)
    # the curve rests on the placeholders: many more points interpolated
    # than kinks + 2
    expect_gt(ref$interpolated, ref$edf + 10)
    expect_equal(pmxvpc:::.rqssExact(x, y, llam, tau)$edf, ref$edf)
  }
})

# ---- The search: unusable fits, the default interval, the end warning ------

lam_vpc <- function(d, scale_x = 1, scale_y = 1, ...) {
  od <- data.table::copy(d$od)[, `:=`(TIME = TIME * scale_x, DV = DV * scale_y)]
  sd <- data.table::copy(d$sd)[, `:=`(TIME = TIME * scale_x, DV = DV * scale_y)]
  observed(od, x = TIME, yobs = DV) %>%
    simulated(sd, ysim = DV) %>%
    binless(...) %>%
    vpcstats()
}

test_that("x in hours, minutes or days gives the same binless VPC with the default search", {
  d <- sim_small(nid = 30, nrep = 3, jitter = TRUE)
  h <- lam_vpc(d)
  for (a in c(60, 1 / 24)) {
    v <- lam_vpc(d, scale_x = a)
    # the same smoothing: lambda scaled by a
    expect_equal(v$llam.qpred - log(a), h$llam.qpred, tolerance = 1e-6)
    expect_equal(v$stats$x / a, h$stats$x)
    for (col in c("y", "lo", "md", "hi")) {
      expect_equal(v$stats[[col]], h$stats[[col]], tolerance = 1e-6, label = sprintf("%s, x x %g", col, a))
    }
  }
})

test_that("the DV in any unit gives the same binless VPC with the default search", {
  d <- sim_small(nid = 30, nrep = 3, jitter = TRUE)
  base <- lam_vpc(d)
  for (c in c(1e-6, 1e6)) {
    v <- lam_vpc(d, scale_y = c)
    expect_equal(v$llam.qpred, base$llam.qpred, tolerance = 1e-6)
    for (col in c("y", "lo", "md", "hi")) {
      expect_equal(v$stats[[col]] / c, base$stats[[col]], tolerance = 1e-6, label = sprintf("%s, DV x %g", col, c))
    }
  }
})

test_that("the default interval is log(range of x) + c(-3, 4), in any unit of x", {
  x <- c(0.5, 2, 7.5, 24)
  expect_equal(pmxvpc:::.llamInterval(NULL, x), log(23.5) + c(-3, 4))
  expect_equal(pmxvpc:::.llamInterval(NULL, 60 * x), log(60) + log(23.5) + c(-3, 4))
  # an interval that is given is used as it is (in the units of x)
  expect_equal(pmxvpc:::.llamInterval(c(0, 7), 60 * x), c(0, 7))
})

test_that("on the bundled data the default search warns that the 95th percentile is at the lower end", {
  o <- lam_obs()
  sim <- data.table::copy(pmxvpc::sim_data)[MDV == 0 & REP <= 3]
  lower <- log(diff(range(o$TIME))) - 3
  # Only the 95th percentile, whose SIC is lower still below the interval
  # (it falls to a minimum near -4.1, with a curve of edf 75).
  expect_warning(
    vpc <- observed(o, x = TIME, yobs = DV) %>%
      simulated(sim, ysim = DV) %>%
      binless() %>%
      vpcstats(),
    "log-lambda: q0\\.95 at the lower end of \\(-0\\.247, 6\\.75\\)\\. Beyond"
  )
  expect_equal(vpc$llam.qpred[["q0.95"]], lower)
  expect_lt(
    pmxvpc:::.rqssExact(o$TIME, o$DV, -4.1, 0.95)$sic,
    pmxvpc:::.rqssExact(o$TIME, o$DV, lower, 0.95)$sic
  )
  # The other two are the minimum of the criterion over the interval (the
  # search itself: known bug C6, test-known-bugs-other.R).
  for (q in c(q0.05 = 0.05, q0.5 = 0.5)) {
    crit <- function(l) pmxvpc:::.llamCriterion(l, q, o$TIME, o$DV)
    expect_lte(
      crit(vpc$llam.qpred[[paste0("q", q)]]),
      llam_search_min(crit, o$TIME) + 1e-6
    )
  }
})

# Few records, x widely spaced: as the fit interpolates the records its
# fidelity goes to 0 and the SIC to -Inf (x in minutes, the old interval
# c(0, 7) chose curves equal to the data).
sparse_data <- function(nrep = 20) {
  set.seed(3)
  n <- 20
  x <- sort(runif(n, 0, 168))
  y <- 100 * exp(-0.02 * x) * exp(rnorm(n, 0, 0.3))
  od <- data.table::data.table(ID = seq_len(n), TIME = x, DV = y)
  sd <- od[rep(seq_len(n), nrep)][, DV := 100 * exp(-0.02 * TIME) * exp(rnorm(.N, 0, 0.3))]
  sd[, REP := rep(seq_len(nrep), each = n)]
  list(od = od, sd = sd)
}

test_that("interpolating fits are never chosen; the search picks the minimum over the usable fits", {
  d <- sparse_data()
  for (a in c(1, 60)) {
    for (interval in list(NULL, c(0, 7))) {
      v <- suppressWarnings(lam_vpc(d, scale_x = a, optimization.interval = interval))
      x <- d$od$TIME * a
      y <- d$od$DV
      for (q in names(v$llam.qpred)) {
        tau <- as.numeric(sub("q", "", q))
        f <- exact_rqss(x, y, v$llam.qpred[[q]], tau)
        lab <- sprintf("%s, x x %g, interval %s", q, a, format(interval))
        # at most half of the 20 records' worth of free parameters ...
        expect_lte(f$edf, 10, label = lab)
        # ... so the curve is not the data
        expect_gt(max(abs(f$fit - y)), 1, label = lab)
        args <- list(x, y, tau)
        if (!is.null(interval)) {
          args$interval <- interval
        }
        expect_lte(f$sic, do.call(ref_search_min, args) + 1e-6, label = lab)
      }
    }
  }
})

test_that("a clear error when no log-lambda gives a usable fit", {
  # three records: even the straight line has edf 2 > 3 / 2
  od <- data.table::data.table(ID = 1:3, TIME = c(1, 2, 4), DV = c(10, 7, 6))
  sd <- od[rep(1:3, 20)][, `:=`(REP = rep(1:20, each = 3), DV = DV * exp(rnorm(60, 0, 0.1)))]
  expect_error(
    observed(od, x = TIME, yobs = DV) %>%
      simulated(sd, ysim = DV) %>%
      binless() %>%
      vpcstats(),
    "No log-lambda.*usable.*q0\\.05.*lambda"
  )
})

test_that("a warning names each percentile and stratum whose log-lambda is at an end of the search", {
  d <- sim_small(nid = 30, nrep = 3, jitter = TRUE)
  # On c(-3, -2) the SIC of the 95th percentile is smallest at the lower end
  # (the other minima lie inside it); by stratum, also the 5th percentile of
  # stratum B, at the lower end, and the 95th, at the upper end.
  expect_warning(
    lam_vpc(d, optimization.interval = c(-3, -2)),
    "q0\\.95 at the lower end of \\(-3, -2\\)"
  )
  od <- data.table::copy(d$od)
  sd <- data.table::copy(d$sd)
  w <- tryCatch(
    observed(od, x = TIME, yobs = DV) %>%
      simulated(sd, ysim = DV) %>%
      stratify(~GRP) %>%
      binless(optimization.interval = c(-3, -2)) %>%
      vpcstats(),
    warning = function(w) conditionMessage(w)
  )
  expect_match(w, "q0\\.05 \\(stratum B\\) at the lower end of \\(-3, -2\\); q0\\.95 \\(stratum B\\) at the upper end")
  # The default search: the minima are inside, no warning.
  expect_no_warning(lam_vpc(d))
})

test_that("no warning where a fit beyond the end would be the same fit; a warning at the end of the usable fits", {
  # A straight line plus noise: at the upper end of the search the fit is the
  # straight line, the fit of every larger lambda.
  set.seed(5)
  n <- 100
  x <- runif(n, 0, 24)
  y <- 10 + 2 * x + rnorm(n, 0, 3)
  up <- log(diff(range(x))) + 4
  expect_equal(exact_rqss(x, y, up, 0.5)$edf, 2)
  s <- list(llam = up, k = 281L, m = 281L, upper = TRUE, below = FALSE)
  expect_identical(pmxvpc:::.llamEnd(s, 0.5, x, y), NA_character_)
  # ... where the fit at the upper end bends, a warning
  s$llam <- 0
  expect_gt(exact_rqss(x, y, 0, 0.5)$edf, 2)
  expect_identical(pmxvpc:::.llamEnd(s, 0.5, x, y), "upper")
  # Six distinct x: at a small lambda the fit passes through the 95th
  # percentile of the records at each x (computed here by quantile(type = 1)
  # where that is unique), and smaller lambdas give the same fit.
  d <- sim_small(nid = 40, nrep = 3)
  x <- d$od$TIME
  y <- d$od$DV
  f <- exact_rqss(x, y, -12, 0.95)
  q <- tapply(y, x, quantile, probs = 0.95, type = 1)
  expect_equal(f$objective, sum(vapply(names(q), function(t) {
    r <- y[x == as.numeric(t)] - q[[t]]
    sum(r * (0.95 - (r < 0)))
  }, numeric(1))), tolerance = 1e-6)
  expect_equal(exact_rqss(x, y, -16, 0.95)$fit, f$fit, tolerance = 1e-8)
  s <- list(llam = -12, k = 1L, m = 281L, upper = FALSE, below = FALSE)
  expect_identical(pmxvpc:::.llamEnd(s, 0.95, x, y), NA_character_)
  # ... where it does not, a warning
  s$llam <- 2
  expect_false(isTRUE(all.equal(exact_rqss(x, y, 2, 0.95)$fit, f$fit)))
  expect_identical(pmxvpc:::.llamEnd(s, 0.95, x, y), "lower")
  # Fits with less smoothing than the chosen one unusable (edf > n / 2): the
  # end of the usable fits. Sparse data, 95th percentile, by default.
  d <- sparse_data()
  expect_warning(
    lam_vpc(d, optimization.interval = log(diff(range(d$od$TIME))) + c(-10, 4)),
    "q0\\.95 at the least smoothing allowed"
  )
})
