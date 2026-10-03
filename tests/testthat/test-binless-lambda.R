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
