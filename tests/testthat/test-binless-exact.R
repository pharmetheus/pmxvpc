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
  # (the 95th percentile is at the lower end of the default interval here,
  # with a warning: test-binless-lambda.R)
  vpc <- suppressWarnings(
    observed(d$od, x = TIME, yobs = DV) %>%
      simulated(d$sd, ysim = DV) %>%
      binless() %>%
      vpcstats()
  )
  chosen <- vpc$llam.qpred
  x <- d$od$TIME
  y <- d$od$DV
  taus <- c(q0.05 = 0.05, q0.5 = 0.5, q0.95 = 0.95)
  excess <- vapply(names(taus), function(q) {
    exact_rqss(x, y, chosen[[q]], taus[[q]])$sic - ref_search_min(x, y, taus[[q]])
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
  # The search over a wide interval (the default one ends above the minimum
  # of the 5th percentile here, which binless() warns about).
  wide <- log(diff(range(d$od$TIME))) + c(-10, 4)
  expect_no_warning(base %>% binless(optimization.interval = wide) %>% vpcstats())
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

test_that("a point that is not the solution is never certified as optimal", {
  # A non-optimal point that the certificate once accepted: the curve g = 0
  # through the three records at 0 (tau = 0.5, so raising g lowers the
  # objective), from a near-singular basis.
  x <- c(
    8.2415872178971767, 3.8495269529521465, 20.437978081405163,
    12.669941950589418, 10.055445190519094, 13.591509874910116,
    19.917313417419791, 20.665337841957808, 2.3113326374441385,
    10.998903846368194, 3.2779790628701448, 19.204103579744697,
    17.497359680011868, 2.2594168670475483, 7.6663923785090446
  )
  y <- c(
    13.998488362630946, 30.997058362998292, 0,
    0, 10.426416012208303, 8.3496690139152694,
    0, 1.7285776872693828, 27.17533043058566,
    8.1133810269915614, 20.19347962733935, 2.143248105178214,
    6.9492056308042303, 26.664122209768859, 24.217199241352635
  )
  b0 <- c(
    -0.88756430660487595, -1.2356466913087596, 0.26741483060923593,
    1.5923967909205736, -0.5368968361670089, -0.32763289105473437,
    2.7488079704479049, -0.013092651315658115, -0.52286405441827843,
    0.15812889583329001, 0.30425485406055719, 0.33004373739230891,
    1.5797530885814377, 1.0022463896586777, -0.61503576092207457
  )
  m <- rqss_lp(x, y, 6, 0.5)
  opt <- exact_rqss(x, y, 6, 0.5)$objective
  v <- pmxvpc:::.lpVertex(m$lp, b0)
  if (!is.null(v$b)) {
    expect_lte(rqss_objective(x, y, coef_fit(v$b, x), 6, 0.5), opt * (1 + 1e-9))
  }
  # Nor from perturbed or random starting points, on tied and untied data.
  set.seed(7)
  for (case in 1:6) {
    n <- 30
    x <- if (case %% 2 == 0) round(runif(n, 0, 24), 1) else runif(n, 0, 24)
    y <- 50 * exp(-0.15 * x) * exp(rnorm(n, 0, 0.4))
    if (case > 3) y[y < 20] <- 0
    tau <- c(0.05, 0.5, 0.95)[case %% 3 + 1]
    llam <- c(0, 3, 6)[case %% 3 + 1]
    m <- rqss_lp(x, y, llam, tau)
    opt <- exact_rqss(x, y, llam, tau)$objective
    starts <- c(
      list(m$coef, rnorm(length(m$coef))),
      lapply(1:6, function(j) {
        m$coef + rnorm(length(m$coef), 0, 10^-j) * (1 + abs(m$coef))
      })
    )
    for (b0 in starts) {
      v <- pmxvpc:::.lpVertex(m$lp, b0)
      if (!is.null(v$b)) {
        expect_lte(
          rqss_objective(x, y, coef_fit(v$b, x), llam, tau),
          opt * (1 + 1e-9)
        )
      }
    }
  }
})

# Many records at one value (BLQ records stored as 0 or as the LLOQ, coarse
# rounding) make the solution a degenerate vertex of the LP: more rows than
# unknowns have a zero residual.
tied_data <- function(n = 200, seed = 11) {
  set.seed(seed)
  x <- runif(n, 0.1, 24)
  y <- 100 * exp(-0.2 * x) * exp(rnorm(n, 0, 0.3))
  list(
    x = x,
    y = list(blq0 = ifelse(y < 5, 0, y), blqL = pmax(y, 5), round = round(y))
  )
}

test_that("fits with many records at one value are exact without solving the full LP", {
  d <- tied_data()
  x <- d$x
  p <- length(unique(x))
  for (k in list(
    list("blq0", 0.05, 2), list("blq0", 0.5, 6.5), list("blqL", 0.05, 6.5),
    list("round", 0.5, 2)
  )) {
    y <- d$y[[k[[1]]]]
    tau <- k[[2]]
    llam <- k[[3]]
    lab <- paste(k, collapse = " ")
    ref <- exact_rqss(x, y, llam, tau)
    sizes <- lp_sizes(fit <- pmxvpc:::.rqssFitted(x, y, llam, tau))
    expect_lte(
      rqss_objective(x, y, fit, llam, tau), ref$objective * (1 + 1e-9),
      label = paste("objective,", lab)
    )
    # The full LP has one unknown per distinct x; it is never needed here.
    expect_lt(max(0L, sizes), p, label = paste("largest LP solved,", lab))
  }
})

test_that("a fit where the full LP's design is numerically singular gives no error", {
  # Near-duplicate x and a large lambda: solving the full LP with the
  # simplex method stops with "Singular design matrix".
  z <- readRDS(test_path("fixtures", "exact-singular.rds"))
  fit <- NULL
  expect_no_error(fit <- pmxvpc:::.rqssFitted(z$x, z$y, z$llam, z$tau))
  ref <- exact_rqss(z$x, z$y, z$llam, z$tau)
  expect_lte(
    rqss_objective(z$x, z$y, fit, z$llam, z$tau),
    ref$objective * (1 + 1e-9)
  )
})

test_that("an error from the simplex method never stops a fit", {
  # rq.fit.br() can stop with an error (e.g. "Singular design matrix" on a
  # numerically singular design); make every call of it fail. The fit then
  # falls back to the best point at hand, at least as good as rqss()'s.
  suppressMessages(trace(
    ".rqBr",
    tracer = quote(stop("Singular design matrix")),
    where = asNamespace("pmxvpc"), print = FALSE
  ))
  withr::defer(suppressMessages(
    untrace(".rqBr", where = asNamespace("pmxvpc"))
  ))
  d <- tied_data()
  x <- d$x
  y <- d$y$blq0
  m <- rqss_lp(x, y, 2, 0.5)
  xu <- sort(unique(x))
  rqss_obj <- rqss_objective(x, y, coef_fit(m$coef, x), 2, 0.5)
  # Column generation and the last resort (which solves the full LP here,
  # 200 unknowns) both use rq.fit.br().
  expect_no_error(pmxvpc:::.lpKinks(m$lp, xu, m$coef))
  b <- NULL
  expect_no_error(b <- pmxvpc:::.lpLastResort(m$lp, xu, list(m$coef)))
  expect_equal(b, m$coef)
  fit <- NULL
  expect_no_error(fit <- pmxvpc:::.rqssFitted(x, y, 2, 0.5))
  expect_lte(rqss_objective(x, y, fit, 2, 0.5), rqss_obj * (1 + 1e-12))
})
