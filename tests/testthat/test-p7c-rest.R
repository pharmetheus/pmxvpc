testthat::local_edition(3)

# LOESS span search (AICc undefined where n - trace - 2 <= 0), the thin-support
# and ULOQ notes, and the k of the categorical GAM.

span_data <- function(n, seed = 4) {
  set.seed(seed)
  x <- sort(runif(n, 0, 12))
  list(x = x, pred = 100 * exp(-0.2 * x))
}

# A stratified, prediction corrected binless VPC where stratum "small" has
# 2 * `nsmall` records (jittered x) and the rest ("big") are many.
span_vpc <- function(nsmall, ...) {
  d <- sim_small(nid = 40, nrep = 30, jitter = TRUE)
  od <- data.table::copy(d$od)
  sd <- data.table::copy(d$sd)
  od[, S := ifelse(ID <= nsmall, "small", "big")]
  sd[, S := rep(od$S, 30)]
  g_base(od, sd) %>%
    predcorrect(pred = PRED) %>%
    stratify(~S) %>%
    binless(optimize = FALSE, lambda = g_L, ...)
}

test_that("the span search only chooses spans where the AICc is defined", {
  for (n in c(18, 30)) {
    d <- span_data(n)
    s <- pmxvpc:::.searchSpan(d$x, d$pred)
    f <- suppressWarnings(loess(pred ~ x, data = d, span = s))
    expect_gt(n - f$trace.hat - 2, 0, label = paste("n - trace - 2 at n =", n))
  }
})

test_that("the span search names the stratum when no span is valid", {
  d <- span_data(6)
  expect_error(
    pmxvpc:::.searchSpan(d$x, d$pred, name = "F"),
    "stratum F"
  )
  # no `name`: still a clear error, not loess's "span is too small"
  expect_error(pmxvpc:::.searchSpan(d$x, d$pred), "No LOESS span")
})

test_that("a small stratum gets a valid span and a real prediction correction", {
  for (nsmall in c(3, 5)) {
    # 18 and 30 records
    v <- span_vpc(nsmall) %>% vpcstats()
    o <- v$obs
    i <- which(o$S == "small")
    expect_length(i, 6 * nsmall)
    # l.ypc = y * lpred / pred: equal to y only where lpred == pred
    ratio <- o$l.ypc[i] / o$y[i]
    expect_true(all(abs(ratio - 1) > 1e-8), label = paste("correction, n =", 6 * nsmall))
    f <- suppressWarnings(loess(PRED ~ TIME, data = data.frame(PRED = v$pred[i], TIME = o$x[i]), span = v$span[["small"]]))
    expect_gt(6 * nsmall - f$trace.hat - 2, 0)
  }
})

test_that("a stratum too small for any span is an error naming the stratum", {
  expect_error(span_vpc(1) %>% vpcstats(), "stratum small")
})

test_that("a span given by the user is used; an unusable one is an error, an interpolating one a warning", {
  # usable: used as given
  v <- span_vpc(5, span = 0.8) %>% vpcstats()
  expect_equal(unname(unlist(v$span)), c(0.8, 0.8))
  # too small for the stratum's data: clear error naming the stratum
  expect_error(span_vpc(3, span = 0.05) %>% vpcstats(), "stratum small")
  # interpolates (AICc undefined): applied, with a warning
  w <- testthat::capture_warnings(span_vpc(3, span = c(0.5, 0.2)) %>% vpcstats())
  expect_true(any(grepl("interpolate", w)))
})

# ULOQ in a binless VPC ----

uloq_vpc <- function(uloq = 150, pc = FALSE) {
  d <- sim_small(nid = 40, nrep = 30)
  od <- data.table::copy(d$od)
  sd <- data.table::copy(d$sd)
  o <- if (is.null(uloq)) {
    g_base(od, sd)
  } else {
    observed(od, x = TIME, yobs = DV, uloq = uloq) %>%
      simulated(sd, ysim = DV)
  }
  if (pc) {
    o <- predcorrect(o, pred = PRED)
    return(binless(o, optimize = FALSE, lambda = g_L, span = 0.6))
  }
  binless(o, optimize = FALSE, lambda = g_L)
}

test_that("binless() without prediction correction warns that it ignores a declared ULOQ", {
  expect_warning(
    uloq_vpc(150) %>% vpcstats(),
    "ULOQ.*without prediction correction.*fitted as they are"
  )
})

test_that("no ULOQ warning with prediction correction, or without a ULOQ", {
  w <- testthat::capture_warnings(uloq_vpc(150, pc = TRUE) %>% vpcstats())
  expect_false(any(grepl("ULOQ", w)))
  w <- testthat::capture_warnings(uloq_vpc(NULL) %>% vpcstats())
  expect_false(any(grepl("ULOQ", w)))
})

test_that("with prediction correction, values above the ULOQ are still removed", {
  v <- uloq_vpc(150, pc = TRUE) %>%
    censoring(alq = DV > 150, uloq = 150) %>%
    vpcstats()
  above <- v$obs$y > 150
  expect_true(any(above))
  expect_true(all(is.na(v$obs$l.ypc[above])))
  expect_false(anyNA(v$obs$l.ypc[!above]))
})

# Categorical binless: the GAM basis ----

cat_sep <- function() {
  # a category seen only late
  set.seed(3)
  x <- runif(300, 0, 10)
  list(x = x, y = as.numeric(x > 8))
}

test_that("categorical binless GAMs use k = 3, the minimum, without mgcv's message", {
  d <- cat_sep()
  w <- testthat::capture_warnings(pmxvpc:::.fitcatgam(d$y, d$x, sp = 1))
  expect_false(any(grepl("basis dimension", w)))
  w <- testthat::capture_warnings(
    pmxvpc:::.gam_optimize(1, d$y, d$x, data.frame(y = d$y, x = d$x))
  )
  expect_false(any(grepl("basis dimension", w)))
  # the same fit as the s(x, k = 1) that mgcv raised to k = 3
  f1 <- suppressWarnings(fitted(mgcv::gam(y ~ s(x, k = 1), family = "binomial", sp = 1, data = data.frame(y = d$y, x = d$x))))
  expect_identical(pmxvpc:::.fitcatgam(d$y, d$x, sp = 1), f1)
})

test_that("any other warning of the categorical GAM reaches the user", {
  # proportions instead of 0/1: mgcv warns about non-integer successes
  d <- cat_sep()
  y <- 0.3 + 0.4 * d$y
  w <- testthat::capture_warnings(pmxvpc:::.fitcatgam(y, d$x, sp = 1))
  expect_true(any(grepl("non-integer #successes", w)))
  w <- testthat::capture_warnings(
    pmxvpc:::.gam_optimize(1, y, d$x, data.frame(y = y, x = d$x))
  )
  expect_true(any(grepl("non-integer #successes", w)))
})
