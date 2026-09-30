# Regression tests for reference-corrected VPCs (refcorrect, refcorrectCFB).
#
# These tests pin CURRENT output and are NOT checked for correctness. A later
# fix that changes a value must update the snapshot deliberately and say why
# in the commit message.
#
# The data are a small self-contained simulation (no bundled extdata, which is
# partly stored in Git LFS). REF is the observation index within a replicate.

testthat::local_edition(3)

rc_data <- function(log_scale = FALSE, n_id = 8, times = c(1, 2, 4, 8),
                    nrep = 6) {
  set.seed(20240601)
  obs <- data.frame(
    ID = rep(seq_len(n_id), each = length(times)),
    TIME = rep(times, n_id)
  )
  n <- nrow(obs)
  obs$PRED <- 10 * exp(-0.15 * obs$TIME) + 1
  obs$DV <- obs$PRED * exp(rnorm(n, 0, 0.3))
  make_sim <- function(tshift, scale) {
    s <- obs[rep(seq_len(n), nrep), c("ID", "TIME", "PRED")]
    s$TIME <- (s$TIME + tshift) * exp(rnorm(n * nrep, 0, 0.1))
    s$PRED <- scale * 10 * exp(-0.15 * s$TIME) + 1
    s$REP <- rep(seq_len(nrep), each = n)
    s$REF <- rep(seq_len(n), nrep)
    s$DV <- s$PRED * exp(rnorm(n * nrep, 0, 0.3))
    s
  }
  sdata <- make_sim(0, 1)
  refdata <- make_sim(0.5, 1.2)
  # PRED of the independent variable (used by IDV_refcorr = TRUE)
  pred_sim <- sdata
  pred_sim$TIME <- sdata$TIME * 0.95
  pred_ref <- refdata
  pred_ref$TIME <- refdata$TIME * 1.1
  if (log_scale) {
    for (nm in c("DV", "PRED")) {
      obs[[nm]] <- log(obs[[nm]])
      sdata[[nm]] <- log(sdata[[nm]])
      refdata[[nm]] <- log(refdata[[nm]])
    }
  }
  list(
    obs = obs, sim = sdata, ref = refdata,
    pred_sim = pred_sim, pred_ref = pred_ref
  )
}

rc_stats <- function(o) {
  o <- o %>%
    binning(bin = "breaks", breaks = c(0, 1.5, 3, 6, 12)) %>%
    vpcstats(qpred = c(0.1, 0.5, 0.9))
  as.data.frame(o$stats)
}

test_that("current output: refcorrect, multiplicative correction", {
  d <- rc_data()
  o <- observed(d$obs, x = TIME, yobs = DV) %>%
    simulated(d$sim, ysim = DV) %>%
    refcorrect(refdata = d$ref, yref = DV, xref = TIME, ypred = PRED)
  expect_snapshot_value(
    data.frame(ypc = o$obs$ypc, x = o$obs$x),
    style = "json2", tolerance = 1e-6
  )
  expect_snapshot_value(rc_stats(o), style = "json2", tolerance = 1e-6)
})

test_that("current output: refcorrect, log-scale additive correction", {
  d <- rc_data(log_scale = TRUE)
  o <- observed(d$obs, x = TIME, yobs = DV, logDV = TRUE) %>%
    simulated(d$sim, ysim = DV) %>%
    refcorrect(refdata = d$ref, yref = DV, xref = TIME, ypred = PRED)
  expect_true(o$cor.log)
  expect_snapshot_value(
    data.frame(ypc = o$obs$ypc, x = o$obs$x),
    style = "json2", tolerance = 1e-6
  )
  expect_snapshot_value(rc_stats(o), style = "json2", tolerance = 1e-6)
})

test_that("current output: refcorrectCFB, lower-bound correction", {
  d <- rc_data()
  o <- observed(d$obs, x = TIME, yobs = DV) %>%
    simulated(d$sim, ysim = DV) %>%
    refcorrectCFB(
      refdata = d$ref, yref = DV, xref = TIME,
      PRED_simdata = d$pred_sim, PRED_refdata = d$pred_ref, lb = -1
    )
  expect_snapshot_value(
    data.frame(ypc = o$obs$ypc, x = o$obs$x),
    style = "json2", tolerance = 1e-6
  )
  expect_snapshot_value(rc_stats(o), style = "json2", tolerance = 1e-6)
})

test_that("current output: refcorrectCFB, log flag (no separate log formula)", {
  # refcorrectCFB has no log branch: `log` only sets cor.log, which makes
  # vpcstats() exponentiate the result of the (identical) correction.
  d <- rc_data()
  o <- observed(d$obs, x = TIME, yobs = DV, logDV = TRUE) %>%
    simulated(d$sim, ysim = DV) %>%
    refcorrectCFB(
      refdata = d$ref, yref = DV, xref = TIME,
      PRED_simdata = d$pred_sim, PRED_refdata = d$pred_ref, lb = -1
    )
  expect_true(o$cor.log)
  expect_snapshot_value(
    data.frame(ypc = o$obs$ypc, x = o$obs$x),
    style = "json2", tolerance = 1e-6
  )
  expect_snapshot_value(rc_stats(o), style = "json2", tolerance = 1e-6)
})

test_that("current output: refcorrect with IDV_refcorr, multiplicative", {
  d <- rc_data()
  o <- observed(d$obs, x = TIME, yobs = DV) %>%
    simulated(d$sim, ysim = DV) %>%
    refcorrect(
      refdata = d$ref, yref = DV, xref = TIME, ypred = PRED,
      PRED_simdata = d$pred_sim, PRED_refdata = d$pred_ref,
      IDV_refcorr = TRUE
    )
  expect_snapshot_value(
    data.frame(ypc = o$obs$ypc, x = o$obs$x),
    style = "json2", tolerance = 1e-6
  )
  expect_snapshot_value(rc_stats(o), style = "json2", tolerance = 1e-6)
})

test_that("current output: refcorrect with IDV_refcorr, log-scale", {
  d <- rc_data(log_scale = TRUE)
  o <- observed(d$obs, x = TIME, yobs = DV, logDV = TRUE) %>%
    simulated(d$sim, ysim = DV) %>%
    refcorrect(
      refdata = d$ref, yref = DV, xref = TIME, ypred = PRED,
      PRED_simdata = d$pred_sim, PRED_refdata = d$pred_ref,
      IDV_refcorr = TRUE
    )
  expect_snapshot_value(
    data.frame(ypc = o$obs$ypc, x = o$obs$x),
    style = "json2", tolerance = 1e-6
  )
  expect_snapshot_value(rc_stats(o), style = "json2", tolerance = 1e-6)
})

test_that("current output: refcorrectCFB with IDV_refcorr", {
  d <- rc_data()
  o <- observed(d$obs, x = TIME, yobs = DV) %>%
    simulated(d$sim, ysim = DV) %>%
    refcorrectCFB(
      refdata = d$ref, yref = DV, xref = TIME,
      PRED_simdata = d$pred_sim, PRED_refdata = d$pred_ref, lb = -1,
      IDV_refcorr = TRUE
    )
  expect_snapshot_value(
    data.frame(ypc = o$obs$ypc, x = o$obs$x),
    style = "json2", tolerance = 1e-6
  )
  expect_snapshot_value(rc_stats(o), style = "json2", tolerance = 1e-6)
})
