# Regression tests for prediction correction.
#
# These tests pin the CURRENT output of predcorrect() combined with binning()
# and binless(), on the normal and the log scale. They are NOT checked for
# correctness. A later fix that changes a pinned value must update the snapshot
# deliberately and say why in the commit.
#
# binless() never optimises its smoothing parameters here: the optimiser has
# been seen to choose different values on different machines, so lambda and
# span are always given explicitly.

testthat::local_edition(3)

# Observed data plus the first few simulated replicates. The simulated rows are
# stacked replicate by replicate, each in the order of the observed rows, which
# is what simulated() expects.
pc_data <- function() {
  obs <- data.table::copy(pmxvpc::obs_data[MDV == 0])
  sim <- data.table::copy(pmxvpc::sim_data[MDV == 0 & REP <= 20])
  # PRED is identical within each NTIME bin in the bundled data, so the bin
  # median and mean would coincide. Perturb it deterministically so that the
  # choice of the median is actually pinned.
  obs$PRED <- sim[REP == 1, PRED] * (1 + 0.1 * sin(seq_len(nrow(obs))))
  list(obs = obs, sim = sim)
}

# Explicit smoothing parameters for binless(): lambda is on the log scale and
# has one value per quantile (5%, 50%, 95%); span is for the LOESS of PRED.
pc_lambda <- c(2, 3, 2)
pc_span <- 0.6

# Workaround for a current defect, not a feature: binless(loess.ypc = TRUE)
# followed by vpcstats() fails with "object 'obs' not found" unless a data frame
# called `obs` (with columns `x` and `pred`) is visible from the package
# namespace, e.g. in the global environment (.autoloess() re-evaluates a loess
# call that refers to `obs`). The span it finds that way is discarded because
# `span` is given explicitly, so the pinned output does not depend on the
# contents of this object. Remove this helper when that is fixed.
with_global_obs <- function(d, code) {
  assign("obs", data.frame(x = d$obs$TIME, pred = d$obs$PRED), envir = globalenv())
  on.exit(rm("obs", envir = globalenv()), add = TRUE)
  force(code)
}

test_that("current output: predcorrect + binning, normal scale", {
  d <- pc_data()
  vpc <- observed(d$obs, x = TIME, y = DV)
  vpc <- simulated(vpc, d$sim, y = DV)
  vpc <- binning(vpc, bin = NTIME)
  vpc <- predcorrect(vpc, pred = PRED)
  vpc <- suppressWarnings(vpcstats(vpc))

  expect_snapshot_value(
    as.data.frame(vpc$stats),
    style = "json2", tolerance = 1e-6
  )
})

test_that("current output: predcorrect + binning, log scale", {
  d <- pc_data()
  vpc <- observed(d$obs, x = TIME, y = DV)
  vpc <- simulated(vpc, d$sim, y = DV)
  vpc <- binning(vpc, bin = NTIME)
  vpc <- predcorrect(vpc, pred = PRED, log = TRUE)
  vpc <- suppressWarnings(vpcstats(vpc))

  expect_snapshot_value(
    as.data.frame(vpc$stats),
    style = "json2", tolerance = 1e-6
  )
})

test_that("current output: predcorrect + binless, normal scale", {
  d <- pc_data()
  vpc <- observed(d$obs, x = TIME, y = DV)
  vpc <- simulated(vpc, d$sim, y = DV)
  vpc <- predcorrect(vpc, pred = PRED)
  vpc <- binless(
    vpc,
    optimize = FALSE, loess.ypc = TRUE, lambda = pc_lambda, span = pc_span
  )
  vpc <- with_global_obs(d, suppressWarnings(vpcstats(vpc)))

  expect_snapshot_value(
    as.data.frame(vpc$stats),
    style = "json2", tolerance = binless_tol()
  )
})

test_that("current output: predcorrect + binless, log scale", {
  d <- pc_data()
  vpc <- observed(d$obs, x = TIME, y = DV)
  vpc <- simulated(vpc, d$sim, y = DV)
  vpc <- predcorrect(vpc, pred = PRED, log = TRUE)
  vpc <- binless(
    vpc,
    optimize = FALSE, loess.ypc = TRUE, lambda = pc_lambda, span = pc_span
  )
  vpc <- with_global_obs(d, suppressWarnings(vpcstats(vpc)))

  expect_snapshot_value(
    as.data.frame(vpc$stats),
    style = "json2", tolerance = binless_tol()
  )
})
