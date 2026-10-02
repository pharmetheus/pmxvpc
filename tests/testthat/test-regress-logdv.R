# Regression tests for observed(..., logDV = TRUE).
#
# These tests pin CURRENT output and are NOT checked for correctness. If a later
# fix changes a value, update the snapshot deliberately and say why in the
# commit message.
#
# The DV is analysed on the log scale (log(DV + 1)); with logDV = TRUE,
# vpcstats() exponentiates y, lo, md and hi in $stats on the way out.

testthat::local_edition(3)

# Bundled data, MDV == 0, with the first `nrep` simulation replicates kept so
# that observed and simulated rows stay aligned as simulated() expects.
logdv_data <- function(nrep = 10) {
  obs <- as.data.table(pmxvpc::obs_data)[MDV == 0]
  sim <- as.data.table(pmxvpc::sim_data)[MDV == 0]
  sim <- sim[seq_len(nrep * nrow(obs))]
  obs[, LNDV := log(DV + 1)]
  sim[, LNDV := log(DV + 1)]
  obs[, LNPRED := log(sim[seq_len(nrow(obs)), PRED] + 1)]
  list(obs = obs, sim = sim)
}

test_that("current output: logDV binning stats are exponentiated", {
  d <- logdv_data()
  vpc <- observed(d$obs, x = TIME, yobs = LNDV, logDV = TRUE)
  vpc <- simulated(vpc, d$sim, ysim = LNDV)
  vpc <- binning(vpc, bin = NTIME)
  vpc <- vpcstats(vpc)

  expect_true(vpc$lnDV)
  expect_snapshot_value(
    as.data.frame(vpc$stats),
    style = "json2",
    tolerance = 1e-6
  )
})

test_that("current output: logDV = FALSE leaves binning stats on the log scale", {
  d <- logdv_data()
  vpc <- observed(d$obs, x = TIME, yobs = LNDV, logDV = FALSE)
  vpc <- simulated(vpc, d$sim, ysim = LNDV)
  vpc <- binning(vpc, bin = NTIME)
  vpc <- vpcstats(vpc)

  expect_false(vpc$lnDV)
  expect_snapshot_value(
    as.data.frame(vpc$stats),
    style = "json2",
    tolerance = 1e-6
  )
})

test_that("current output: logDV stratified binning stats are exponentiated", {
  d <- logdv_data()
  vpc <- observed(d$obs, x = TIME, yobs = LNDV, logDV = TRUE)
  vpc <- simulated(vpc, d$sim, ysim = LNDV)
  vpc <- stratify(vpc, ~STUDY)
  vpc <- binning(vpc, bin = NTIME)
  vpc <- vpcstats(vpc, qpred = c(0.1, 0.5, 0.9), conf.level = 0.8)

  expect_snapshot_value(
    as.data.frame(vpc$stats),
    style = "json2",
    tolerance = 1e-6
  )
})

test_that("current output: logDV with log-scale prediction correction", {
  d <- logdv_data()
  vpc <- observed(d$obs, x = TIME, yobs = LNDV, pred = LNPRED, logDV = TRUE)
  vpc <- simulated(vpc, d$sim, ysim = LNDV)
  vpc <- binning(vpc, bin = NTIME)
  vpc <- predcorrect(vpc, log = TRUE)
  vpc <- vpcstats(vpc)

  expect_snapshot_value(
    as.data.frame(vpc$stats),
    style = "json2",
    tolerance = 1e-6
  )
  expect_snapshot_value(
    as.data.frame(head(vpc$obs[, .(x, y, ypc)], 60)),
    style = "json2",
    tolerance = 1e-6
  )
})

test_that("current output: logDV binless stats are exponentiated", {
  d <- logdv_data(nrep = 5)
  vpc <- observed(d$obs, x = TIME, yobs = LNDV, logDV = TRUE)
  vpc <- simulated(vpc, d$sim, ysim = LNDV)
  vpc <- binless(vpc, optimize = FALSE, lambda = c(3, 5, 2))
  vpc <- suppressWarnings(vpcstats(vpc))

  expect_snapshot_value(
    as.data.frame(vpc$stats),
    style = "json2",
    tolerance = binless_tol()
  )
})
