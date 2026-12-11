# The strata, bins, limits, PRED and dropout flag of the simulated rows are
# read through internal accessors. With paired rows, every replicate has the
# rows of the observed data, and the accessors return the observed values
# repeated once per replicate.

testthat::local_edition(3)

sim_rows_vpc <- function() {
  d <- sim_small(nid = 12, nrep = 4)
  d$od[, LLOQ := ifelse(GRP == "A", 30, 60)]
  d$od[, ULOQ := ifelse(GRP == "A", 150, 300)]
  vpc <- simulated(observed(d$od, x = TIME, yobs = DV), d$sd, ysim = DV)
  vpc <- censoring(vpc, lloq = LLOQ, uloq = ULOQ)
  vpc <- stratify(vpc, ~GRP)
  vpc <- binning(vpc, bin = TIME)
  predcorrect(vpc, pred = PRED)
}

test_that("the strata and bins of paired simulated rows are the observed ones, once per replicate", {
  vpc <- sim_rows_vpc()
  nobs <- nrow(vpc$obs)
  sb <- .simStratbin(vpc)
  expect_identical(nrow(sb), nrow(vpc$sim))
  expect_identical(names(sb), c("GRP", "bin"))
  expect_identical(
    as.data.frame(sb),
    as.data.frame(vpc$.stratbin[rep(seq_len(nobs), 4)])
  )
  # two strata and six bins, so a shifted or constant result would differ
  expect_identical(nrow(unique(sb)), 12L)
})

test_that("the limits of paired simulated rows are the observed ones, once per replicate", {
  vpc <- sim_rows_vpc()
  lim <- .simLimits(vpc)
  expect_identical(lim$lloq, rep(vpc$obs$lloq, 4))
  expect_identical(lim$uloq, rep(vpc$obs$uloq, 4))
  expect_setequal(lim$lloq, c(30, 60))
  expect_setequal(lim$uloq, c(150, 300))
})

test_that("without declared limits the simulated rows have infinite limits", {
  d <- sim_small(nid = 4, nrep = 2)
  vpc <- simulated(observed(d$od, x = TIME, yobs = DV), d$sd, ysim = DV)
  lim <- .simLimits(vpc)
  expect_identical(lim$lloq, rep(-Inf, nrow(vpc$sim)))
  expect_identical(lim$uloq, rep(Inf, nrow(vpc$sim)))
})

test_that("the PRED of paired simulated rows is the observed one, once per replicate", {
  vpc <- sim_rows_vpc()
  expect_identical(.simPred(vpc), rep(vpc$pred, 4))
  expect_gt(length(unique(.simPred(vpc))), 6)
})

test_that("the median PRED of the bin of paired simulated rows is the observed one, once per replicate", {
  vpc <- sim_rows_vpc()
  mpred <- seq_len(nrow(vpc$obs)) / 7
  expect_identical(.simMedianPred(vpc, mpred), rep(mpred, 4))
})

test_that("without dropout flags no simulated row is flagged", {
  vpc <- sim_rows_vpc()
  expect_identical(.simMiss(vpc), rep(FALSE, nrow(vpc$sim)))
})
