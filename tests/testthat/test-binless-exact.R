# binless() fits each percentile curve as the exact solution of the linear
# programme of quantreg::rqss(). rqss()'s interior-point solver (rq.fit.sfn)
# can stop early ("tiny diagonals replaced with Inf when calling blkfct"),
# returning an unconverged point, and even when it converges its solution
# does not interpolate any point exactly, so rqss() undercounts the
# interpolated points that the SIC of the lambda search counts. The
# references here are exact simplex solutions of the same LP built
# independently (exact_rqss(), helper-exact-rqss.R).

ex_data <- function(nid = 30, seed = 1) {
  sim_small(nid = nid, nrep = 2, jitter = TRUE, seed = seed)
}

test_that("binless fits and their SIC are the exact LP solution where quantreg's solver stops early", {
  d <- ex_data()
  x <- d$od$TIME
  y <- d$od$DV
  for (k in list(c(0.05, 2.45), c(0.5, 1.854))) {
    tau <- k[1]
    llam <- k[2]
    # rqss() stops early here with the quantreg build this was written on;
    # other builds (CI's) converge. The assertions below hold either way.
    ref <- exact_rqss(x, y, llam, tau)
    fit <- pmxvpc:::.rqssFitted(x, y, llam, tau)
    expect_equal(fit, ref$fit, tolerance = 1e-6)
    # At least as good as the simplex solution (which can be off by ~1e-8
    # relative itself).
    expect_lte(rqss_objective(x, y, fit, llam, tau), ref$objective * (1 + 1e-9))
    # The SIC counts the points the exact fit interpolates (4 here; rqss()
    # counts 0).
    expect_equal(ref$edf, 4)
    expect_equal(pmxvpc:::.llamCriterion(llam, tau, x, y), ref$sic, tolerance = 1e-9)
  }
})

test_that("the SIC counts the interpolated points of the exact fit also where quantreg converges", {
  d <- ex_data()
  x <- d$od$TIME
  y <- d$od$DV
  tau <- 0.05
  llam <- 4
  # With the quantreg build this was written on, rqss() converges here but
  # interpolates no point to within 1e-5, so it undercounts the edf; that
  # depends on the build, the assertions below don't.
  ref <- exact_rqss(x, y, llam, tau)
  expect_equal(pmxvpc:::.rqssFitted(x, y, llam, tau), ref$fit, tolerance = 1e-6)
  expect_equal(pmxvpc:::.llamCriterion(llam, tau, x, y), ref$sic, tolerance = 1e-9)
})

test_that("the lambda search picks the minimum of the SIC of the exact fits", {
  d <- sim_small(nid = 15, nrep = 2, jitter = TRUE, seed = 1)
  vpc <- observed(d$od, x = TIME, yobs = DV) %>%
    simulated(d$sd, ysim = DV) %>%
    binless() %>%
    vpcstats()
  chosen <- vpc$llam.qpred
  x <- d$od$TIME
  y <- d$od$DV
  grid <- seq(0, 7, by = 0.05)
  taus <- c(q0.05 = 0.05, q0.5 = 0.5, q0.95 = 0.95)
  excess <- vapply(names(taus), function(q) {
    sic <- function(llam) exact_rqss(x, y, llam, taus[[q]])$sic
    sic(chosen[[q]]) - min(vapply(grid, sic, numeric(1)))
  }, numeric(1))
  expect_lte(
    max(excess), 1e-6,
    label = paste0(
      "largest excess SIC (",
      paste(names(excess), signif(excess, 4), sep = " = ", collapse = ", "),
      ")"
    )
  )
})

test_that("replicate fits are the exact LP solution where quantreg's solver stops early", {
  d <- ex_data()
  sim <- data.table::data.table(x = d$sd$TIME, y = d$sd$DV, repl = d$sd$REP)
  tau <- 0.05
  llam <- 3
  fits <- pmxvpc:::.fitrepl(sim, list(llam), tau, "y")
  for (r in 1:2) {
    i <- sim$repl == r
    # rqss() stops early on these replicates with the quantreg build this
    # was written on (not with every build); the fit is exact either way.
    expect_equal(
      fits$q0.05[i],
      exact_rqss(sim$x[i], sim$y[i], llam, tau)$fit,
      tolerance = 1e-6
    )
  }
})

test_that("quantreg's solver stopping early gives no warning from binless()", {
  d <- ex_data()
  base <- observed(d$od, x = TIME, yobs = DV) %>% simulated(d$sd, ysim = DV)
  # Each of these lambdas makes rqss() stop early on the observed data.
  expect_no_warning(
    base %>% binless(optimize = FALSE, lambda = c(2.45, 1.854, 1.308)) %>% vpcstats()
  )
  expect_no_warning(base %>% binless() %>% vpcstats())
  # x in days: close x make rqss()'s system near-singular, and SparseM's
  # Cholesky warns "singularity problem" (with the quantreg build this was
  # written on). The exact fit replaces quantreg's point, so the warning says
  # nothing about the result.
  d <- sim_small(nid = 40, nrep = 30, jitter = TRUE)
  days <- observed(d$od[, TIME := TIME / 24], x = TIME, yobs = DV) %>%
    simulated(d$sd[, TIME := TIME / 24], ysim = DV)
  expect_no_warning(
    days %>% binless(optimize = FALSE, lambda = c(4.5, 4.5, 4.5)) %>% vpcstats()
  )
  x <- d$od$TIME
  y <- d$od$DV
  expect_lte(
    rqss_objective(x, y, pmxvpc:::.rqssFitted(x, y, 4.5, 0.05), 4.5, 0.05),
    exact_rqss(x, y, 4.5, 0.05)$objective * (1 + 1e-9)
  )
})

test_that("only SparseM's singularity warning is held back", {
  expect_no_warning(pmxvpc:::.muffleSingularity(warning("singularity problem")))
  expect_warning(pmxvpc:::.muffleSingularity(warning("another problem")), "another problem")
  expect_identical(pmxvpc:::.muffleSingularity(1 + 1), 2)
})
