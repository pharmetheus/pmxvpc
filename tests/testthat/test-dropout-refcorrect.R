# Reference correction with dropout flags (paired rows). The correction is
# calculated from all rows and replicates; the flagged values are left out
# afterwards, in vpcstats().

testthat::local_edition(3)

q3 <- c(0.25, 0.5, 0.75)
q7 <- function(x, p) unname(quantile(x, p, type = 7))

rc_vpc <- function(d, yobs = "DV", flags = TRUE, flags.first = FALSE) {
  d$obs$Y <- d$obs[[yobs]]
  vpc <- simulated(observed(d$obs, x = TIME, yobs = Y), d$sim, ysim = DV)
  if (flags && flags.first) vpc <- dropout(vpc, obs = MISS, sim = MISS)
  vpc <- refcorrect(vpc, refdata = d$ref, yref = DV, ypred = PRED)
  if (flags && !flags.first) vpc <- dropout(vpc, obs = MISS, sim = MISS)
  vpc
}

test_that("refcorrect() gives no warning for the missing DV of the observed records after dropout", {
  d <- dropout_rc()
  expect_warning(rc_vpc(d), NA)
  expect_warning(rc_vpc(d, flags.first = TRUE), NA)
})

test_that("refcorrect() gives no warning for a placeholder DV of 0 on the observed records after dropout", {
  expect_warning(rc_vpc(dropout_rc(placeholder = 0)), NA)
})

test_that("the reference-corrected values of the records that are not flagged do not depend on the flags or on the placeholder", {
  d <- dropout_rc()
  flagged <- rc_vpc(d)
  # the same study with an observed value on every row and no flags
  complete <- rc_vpc(d, yobs = "FULL", flags = FALSE)
  zero <- rc_vpc(dropout_rc(placeholder = 0))
  keep <- !d$obs$MISS
  expect_identical(flagged$obs$ypc[keep], complete$obs$ypc[keep])
  expect_identical(zero$obs$ypc[keep], complete$obs$ypc[keep])
  # every simulated value is corrected, flagged or not: the standard
  # deviations of a row are taken over all replicates
  expect_identical(flagged$sim$ypc, complete$sim$ypc)
  expect_false(anyNA(flagged$sim$ypc))
  expect_true(any(flagged$sim$miss))
})

test_that("after refcorrect() the percentiles are taken over the corrected values that are not flagged", {
  vpc <- vpcstats(binning(rc_vpc(dropout_rc()), bin = TIME), qpred = q3)
  obs <- vpc$obs
  sim <- vpc$sim
  for (b in c(4, 8)) {
    st <- as.data.frame(vpc$stats[bin == b])
    expect_equal(st$y, q7(obs$ypc[obs$x == b & !obs$miss], q3))
    # the median over the replicates of the median of each replicate
    med <- vapply(split(sim[x == b & !miss], by = "repl"), function(s) q7(s$ypc, 0.5), 1)
    expect_equal(st$md[2], median(med))
  }
  # the observed median of the last bin moves when the flags are ignored
  ignored <- vpcstats(binning(rc_vpc(dropout_rc(placeholder = 0), flags = FALSE), bin = TIME), qpred = q3)
  expect_false(isTRUE(all.equal(ignored$stats[bin == 8]$y, vpc$stats[bin == 8]$y)))
})

test_that("dropout() before or after refcorrect() gives the same statistics", {
  d <- dropout_rc()
  after <- vpcstats(binning(rc_vpc(d), bin = TIME))
  before <- vpcstats(binning(rc_vpc(d, flags.first = TRUE), bin = TIME))
  expect_identical(before$stats, after$stats)
  expect_identical(before$pctmiss, after$pctmiss)
})

test_that("refcorrectCFB() with dropout flags: no warning, and the flagged values are left out", {
  n <- 20
  obs <- pmxvpc::dropout_obs
  sim <- pmxvpc::dropout_sim[pmxvpc::dropout_sim$REP <= n, ]
  ref <- pmxvpc::dropout_ref[pmxvpc::dropout_ref$REP <= n, ]
  vpc <- simulated(observed(obs, x = TIME / 168, yobs = CFB), sim, ysim = CFB)
  vpc <- dropout(vpc, obs = MISS == 1, sim = MISS == 1)
  expect_warning(
    vpc <- refcorrectCFB(vpc, lb = -100, yref = CFB, ypred = PRED_CFB, refdata = ref),
    NA
  )
  expect_false(anyNA(vpc$sim$ypc))
  vpc <- vpcstats(binning(vpc, bin = TIME / 168), qpred = q3)
  o <- vpc$obs
  expect_equal(vpc$stats[bin == 16]$y, q7(o$ypc[o$x == 16 & !o$miss], q3))
  expect_equal(vpc$pctmiss[bin == 16]$y, 100 * mean(o$miss[o$x == 16]))
})

test_that("the reference correction of the independent variable stops when dropout flags are declared", {
  d <- dropout_rc()
  vpc <- simulated(observed(d$obs, x = TIME, yobs = DV), d$sim, ysim = DV)
  vpc <- dropout(vpc, obs = MISS, sim = MISS)
  expect_error(
    refcorrect(
      vpc,
      refdata = d$ref, yref = DV, xref = TIME, ypred = PRED,
      PRED_simdata = d$pred_sim, PRED_refdata = d$pred_ref, IDV_refcorr = TRUE
    ),
    "IDV_refcorr = TRUE.*dropout flags"
  )
  expect_error(
    refcorrectCFB(
      vpc,
      lb = -100, refdata = d$ref, yref = DV, xref = TIME, ypred = PRED,
      PRED_simdata = d$pred_sim, PRED_refdata = d$pred_ref, IDV_refcorr = TRUE
    ),
    "IDV_refcorr = TRUE.*dropout flags"
  )
})

test_that("dropout() stops after a reference correction of the independent variable", {
  d <- dropout_rc()
  d$obs$DV <- d$obs$FULL
  vpc <- simulated(observed(d$obs, x = TIME, yobs = DV), d$sim, ysim = DV)
  vpc <- refcorrect(
    vpc,
    refdata = d$ref, yref = DV, xref = TIME, ypred = PRED,
    PRED_simdata = d$pred_sim, PRED_refdata = d$pred_ref, IDV_refcorr = TRUE
  )
  expect_error(dropout(vpc, obs = MISS, sim = MISS), "IDV_refcorr = TRUE")
})
