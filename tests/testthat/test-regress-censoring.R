# These tests pin the CURRENT output of censoring combined with prediction
# correction. They are NOT checked for correctness. A later fix that changes a
# value must update the snapshot deliberately and say why in the commit.
#
# Censoring limits (bundled data, MDV == 0, 550 observations):
#   LLOQ = 10 (BLQ: DV < LLOQ), ULOQ = 110 (ALQ: DV > ULOQ)
testthat::local_edition(3)

make_censored_vpc <- function(blq = TRUE, alq = TRUE) {
  obs <- data.table::as.data.table(pmxvpc::obs_data)[MDV == 0]
  sim <- data.table::as.data.table(pmxvpc::sim_data)[MDV == 0]
  sim <- sim[REP <= 20]
  obs$PRED <- sim[REP == 1, PRED]
  obs$LLOQ <- 10
  obs$ULOQ <- 110
  sim$LLOQ <- 10
  sim$ULOQ <- 110

  vpc <- simulated(observed(obs, x = TIME, yobs = DV), sim, ysim = DV)
  if (blq && alq) {
    vpc <- censoring(vpc, blq = DV < LLOQ, lloq = LLOQ, alq = DV > ULOQ, uloq = ULOQ)
  } else if (blq) {
    vpc <- censoring(vpc, blq = DV < LLOQ, lloq = LLOQ)
  } else {
    vpc <- censoring(vpc, alq = DV > ULOQ, uloq = ULOQ)
  }
  vpc <- binning(vpc, bin = NTIME)
  vpc <- predcorrect(vpc, pred = PRED)
  suppressWarnings(vpcstats(vpc, qpred = c(0.1, 0.5, 0.9)))
}

test_that("current output: BLQ censoring with prediction correction", {
  set.seed(1)
  vpc <- make_censored_vpc(blq = TRUE, alq = FALSE)
  expect_snapshot_value(as.data.frame(vpc$stats), style = "json2", tolerance = 1e-6)
  # The percentage BLQ is computed from every row, before the censored values
  # are removed (C2).
  expect_snapshot_value(as.data.frame(vpc$pctblq), style = "json2", tolerance = 1e-6)
  expect_null(vpc$pctalq)
  expect_identical(names(vpc$.stratbin), "bin")
})

test_that("current output: ALQ censoring with prediction correction", {
  set.seed(1)
  vpc <- make_censored_vpc(blq = FALSE, alq = TRUE)
  expect_snapshot_value(as.data.frame(vpc$stats), style = "json2", tolerance = 1e-6)
  expect_null(vpc$pctblq)
  expect_snapshot_value(as.data.frame(vpc$pctalq), style = "json2", tolerance = 1e-6)
  expect_identical(names(vpc$.stratbin), "bin")
})

test_that("current output: BLQ and ALQ censoring together with prediction correction", {
  set.seed(1)
  vpc <- make_censored_vpc(blq = TRUE, alq = TRUE)
  expect_snapshot_value(as.data.frame(vpc$stats), style = "json2", tolerance = 1e-6)
  expect_snapshot_value(as.data.frame(vpc$pctblq), style = "json2", tolerance = 1e-6)
  expect_snapshot_value(as.data.frame(vpc$pctalq), style = "json2", tolerance = 1e-6)
  expect_identical(names(vpc$.stratbin), "bin")
})
