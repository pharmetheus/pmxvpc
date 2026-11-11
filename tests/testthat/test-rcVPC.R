# rcVPC on the example data in inst/extdata/rcVPC (50 replicates of a PK-PD
# simulation, written by data-raw/thin-extdata.R). The data are read with
# pmxdata, as in the report template.

read_rcvpc_example <- function() {
  modDevDir <- system.file("extdata", "rcVPC", package = "pmxvpc")
  factorFile <- file.path(modDevDir, "FactorsColors.csv")
  Cnames <- c(
    "REP", "REF", "STUDY", "ID", "TIME", "TYPE", "DOSE", "AMT",
    "ADDL", "II", "MDV", "DV", "PRED", "WTE", "CP", "CSS", "CDV"
  )
  read_sim <- function(runno) {
    obj <- pmxdata::sim_obj(
      runno = runno, modDevDir = modDevDir, fileType = "vpctab",
      asCsv = TRUE, factorFilename = factorFile
    )
    d <- pmxdata::sim_data(obj,
      header = FALSE, headerNames = Cnames, addFactors = TRUE
    )
    d[d$TYPE == 1, ]
  }
  gof <- pmxdata::gof_data(
    skip = 0, runno = 1, modDevDir = modDevDir, fileType = "xptab",
    asCsv = TRUE, factorFilename = factorFile
  )
  odata <- pmxdata::plot_data(gof, addFactors = TRUE)
  list(
    odata = odata[odata$TYPE == 1, ],
    sdata = read_sim(2),
    refdata = read_sim(3)
  )
}

test_that("refcorrect vpcstats is correct", {
  skip_if_not_installed("pmxdata")
  d <- read_rcvpc_example()

  rcVPC <- observed(d$odata, x = TIME, yobs = DV) %>%
    simulated(d$sdata, ysim = DV) %>%
    refcorrect(
      refdata = d$refdata,
      yref = DV,
      xref = TIME,
      ypred = PRED
    ) %>%
    binning(bin = TIME) %>%
    vpcstats(qpred = c(0.1, 0.5, 0.9))

  stats <- fread(test_path("ref", "rcVPC_stats.csv"),
    colClasses = c(qname = "factor")
  )
  stats$bin <- as.factor(stats$bin)
  setkeyv(stats, c("xbin"))

  # Check for equality, dispatches to data.table::all.equal method
  testthat::expect_identical(all.equal(rcVPC$stats, stats), TRUE)
})

# The reference-corrected percentiles of refcorrect() written out step by step
# in base R, from the formula in ?refcorrect, for the observation times in
# `times`. It does not call refcorrect(), binning() or vpcstats(). With the
# data of this file it reproduces ref/rcVPC_stats.csv.
test_that("refcorrect percentiles agree with a hand calculation", {
  skip_if_not_installed("pmxdata")
  d <- read_rcvpc_example()
  o <- d$odata
  s <- d$sdata
  r <- d$refdata
  nrep <- length(unique(s$REP))
  n <- nrow(o)
  expect_equal(nrow(s), n * nrep)

  # Pair each simulated record with the reference record of the same REP, REF.
  r <- r[match(paste(s$REP, s$REF), paste(r$REP, r$REF)), ]
  expect_false(anyNA(r$REF))

  # Prediction correction: DV * PRED_ref / PRED_sim, on the log scale.
  ln_sim <- log(s$DV * r$PRED / s$PRED)
  ln_ref <- log(r$DV)
  ln_obs <- log(rep(o$DV, nrep) * r$PRED / s$PRED)

  # Variability correction: the standard deviation per REF across replicates.
  sd_sim <- ave(ln_sim, s$REF, FUN = sd)
  sd_ref <- ave(ln_ref, s$REF, FUN = sd)
  centre <- log(r$PRED)
  sim_c <- exp(centre + (ln_sim - centre) * sd_ref / sd_sim)
  obs_all <- exp(centre + (ln_obs - centre) * sd_ref / sd_sim)
  obs_c <- obs_all[s$REP == min(s$REP)]

  stats <- fread(test_path("ref", "rcVPC_stats.csv"))
  q <- c(0.1, 0.5, 0.9)
  expect_setequal(stats$bin, unique(o$TIME))
  # The bins are the distinct observation times.
  for (tm in unique(stats$bin)) {
    b <- tm
    obs_q <- unname(quantile(obs_c[o$TIME == tm], q, type = 7))
    per_rep <- sapply(split(sim_c[s$TIME == tm], s$REP[s$TIME == tm]),
      quantile,
      probs = q, type = 7
    )
    for (i in seq_along(q)) {
      got <- stats[bin == b & qname == paste0("q", q[i])]
      expect_equal(got$y, obs_q[i], tolerance = 1e-8)
      expect_equal(got$lo, unname(quantile(per_rep[i, ], 0.05, type = 7)),
        tolerance = 1e-8
      )
      expect_equal(got$md, unname(quantile(per_rep[i, ], 0.5, type = 7)),
        tolerance = 1e-8
      )
      expect_equal(got$hi, unname(quantile(per_rep[i, ], 0.95, type = 7)),
        tolerance = 1e-8
      )
    }
  }
})

# The bundled synthetic data (rc_obs, rc_sim, rc_ref, rc_sim_pred,
# rc_ref_pred) used by the examples of refcorrect() and refcorrectCFB().
test_that("the bundled rc_* data pair up by REP and REF", {
  key <- function(d) paste(d$REP, d$REF)
  expect_equal(key(rc_sim), key(rc_ref))
  expect_equal(key(rc_sim), key(rc_sim_pred))
  expect_equal(key(rc_sim), key(rc_ref_pred))
  expect_equal(rc_sim$REF[rc_sim$REP == 1], rc_obs$REF)
  expect_equal(rc_sim$TIME[rc_sim$REP == 1], rc_obs$TIME)
  expect_gte(length(unique(rc_sim$REP)), 20)
  expect_equal(unique(rc_ref$DOSE), 200)
  expect_gt(length(unique(rc_sim$DOSE)), 1)
  expect_true(all(rc_sim$PRED > 0 & rc_ref$PRED > 0 & rc_sim$DV > 0))
})

test_that("the refcorrect() example data give one row per bin and quantile", {
  vpc <- observed(rc_obs, x = TIME, yobs = DV) %>%
    simulated(rc_sim, ysim = DV) %>%
    refcorrect(refdata = rc_ref, yref = DV, xref = TIME, ypred = PRED) %>%
    binning(bin = TIME) %>%
    vpcstats(qpred = c(0.1, 0.5, 0.9))
  expect_equal(nrow(vpc$stats), 3 * length(unique(rc_obs$TIME)))
  expect_false(anyNA(vpc$stats))
})

test_that("the refcorrectCFB() example data give one row per bin and quantile", {
  vpc <- observed(rc_obs, x = TIME, yobs = CFB) %>%
    simulated(rc_sim, ysim = CFB) %>%
    refcorrectCFB(
      lb = -100, yref = CFB, xref = TIME, refdata = rc_ref,
      PRED_simdata = rc_sim_pred, PRED_refdata = rc_ref_pred
    ) %>%
    binning(bin = TIME) %>%
    vpcstats(qpred = c(0.1, 0.5, 0.9))
  expect_equal(nrow(vpc$stats), 3 * length(unique(rc_obs$TIME)))
  expect_false(anyNA(vpc$stats))
})

test_that("the rc_* data work with IDV_refcorr (concentration as x)", {
  vpc <- observed(rc_obs, x = DV, yobs = CFB) %>%
    simulated(rc_sim, ysim = CFB) %>%
    refcorrectCFB(
      lb = -100, yref = CFB, xref = DV, refdata = rc_ref,
      PRED_simdata = rc_sim_pred, PRED_refdata = rc_ref_pred,
      IDV_refcorr = TRUE
    ) %>%
    binning(bin = "ntile", nbins = 5) %>%
    vpcstats(qpred = c(0.1, 0.5, 0.9))
  expect_equal(nrow(vpc$stats), 15)
  expect_false(anyNA(vpc$stats))
})

test_that("refcorrectCFB() with ypred matches legacy PRED_simdata", {
  vpc_legacy <- observed(rc_obs, x = TIME, yobs = CFB) %>%
    simulated(rc_sim, ysim = CFB) %>%
    refcorrectCFB(
      lb = -100, yref = CFB, xref = TIME, refdata = rc_ref,
      PRED_simdata = rc_sim_pred, PRED_refdata = rc_ref_pred
    ) %>%
    binning(bin = TIME) %>%
    vpcstats(qpred = c(0.1, 0.5, 0.9))

  vpc_ypred <- observed(rc_obs, x = TIME, yobs = CFB) %>%
    simulated(rc_sim, ysim = CFB) %>%
    refcorrectCFB(
      lb = -100, yref = CFB, ypred = PRED_CFB, refdata = rc_ref
    ) %>%
    binning(bin = TIME) %>%
    vpcstats(qpred = c(0.1, 0.5, 0.9))

  expect_equal(as.data.frame(vpc_ypred$stats), as.data.frame(vpc_legacy$stats))
})

test_that("refcorrectCFB() with IDV_refcorr and ypred/xpred matches legacy PRED_simdata", {
  vpc_legacy <- observed(rc_obs, x = DV, yobs = CFB) %>%
    simulated(rc_sim, ysim = CFB) %>%
    refcorrectCFB(
      lb = -100, yref = CFB, xref = DV, refdata = rc_ref,
      PRED_simdata = rc_sim_pred, PRED_refdata = rc_ref_pred,
      IDV_refcorr = TRUE
    ) %>%
    binning(bin = "ntile", nbins = 5) %>%
    vpcstats(qpred = c(0.1, 0.5, 0.9))

  vpc_xpred <- observed(rc_obs, x = DV, yobs = CFB) %>%
    simulated(rc_sim, ysim = CFB) %>%
    refcorrectCFB(
      lb = -100, yref = CFB, ypred = PRED_CFB,
      xref = DV, xpred = PRED, refdata = rc_ref,
      IDV_refcorr = TRUE
    ) %>%
    binning(bin = "ntile", nbins = 5) %>%
    vpcstats(qpred = c(0.1, 0.5, 0.9))

  expect_equal(as.data.frame(vpc_xpred$stats), as.data.frame(vpc_legacy$stats))
})

test_that("the er_* data give an exposure-response rcVPC at the end of treatment", {
  expect_equal(nrow(er_sim), nrow(er_obs) * max(er_sim$REP))
  expect_equal(nrow(er_ref), nrow(er_sim))
  expect_true(all(er_ref$TIME == 16 * 168))
  # Every simulated record of a subject has the observed CTROUGH of that subject
  expect_equal(er_sim$CTROUGH, rep(er_obs$CTROUGH, max(er_sim$REP)))

  vpc <- observed(er_obs, x = CTROUGH, yobs = CFB) %>%
    simulated(er_sim, ysim = CFB) %>%
    refcorrectCFB(lb = -100, yref = CFB, ypred = PRED_CFB, refdata = er_ref) %>%
    binning(bin = "ntile", nbins = 6) %>%
    vpcstats(qpred = c(0.1, 0.5, 0.9))
  expect_equal(nrow(vpc$stats), 18)
  expect_false(anyNA(vpc$stats))

  # Moving the observations to week 16 increases the effect at low exposure,
  # where many observations were made before the effect had built up
  raw <- observed(er_obs, x = CTROUGH, yobs = CFB) %>%
    simulated(er_sim, ysim = CFB) %>%
    binning(bin = "ntile", nbins = 6) %>%
    vpcstats(qpred = c(0.1, 0.5, 0.9))
  md <- function(v) v$stats[v$stats$qname == "q0.5" & v$stats$bin == 1, ]$md
  expect_lt(md(vpc), md(raw))
})

test_that("an xpred, PRED_simdata or PRED_refdata that would not be used is an error", {
  conc <- observed(rc_obs, x = TIME, yobs = DV) %>% simulated(rc_sim, ysim = DV)
  cfb <- observed(rc_obs, x = TIME, yobs = CFB) %>% simulated(rc_sim, ysim = CFB)

  # xpred without IDV_refcorr
  expect_error(
    refcorrect(conc, refdata = rc_ref, yref = DV, ypred = PRED, xpred = PRED),
    "xpred.*IDV_refcorr"
  )
  expect_error(
    refcorrectCFB(cfb,
      lb = -100, yref = CFB, ypred = PRED_CFB, refdata = rc_ref,
      xpred = PRED
    ),
    "xpred.*IDV_refcorr"
  )
  # Prediction data sets that nothing reads
  expect_error(
    refcorrect(conc,
      refdata = rc_ref, yref = DV, ypred = PRED,
      PRED_simdata = rc_sim_pred, PRED_refdata = rc_ref_pred
    ),
    "PRED_simdata.*not used"
  )
  expect_error(
    refcorrectCFB(cfb,
      lb = -100, yref = CFB, ypred = PRED_CFB, refdata = rc_ref,
      PRED_simdata = rc_sim_pred, PRED_refdata = rc_ref_pred
    ),
    "PRED_simdata.*not used"
  )
  expect_error(
    refcorrect(conc,
      refdata = rc_ref, yref = DV, ypred = PRED, xref = TIME, xpred = PRED,
      PRED_simdata = rc_sim_pred, PRED_refdata = rc_ref_pred, IDV_refcorr = TRUE
    ),
    "PRED_simdata.*not used"
  )
})

test_that("refcorrectCFB() with ypred and IDV_refcorr names a missing PRED_refdata", {
  expect_error(
    observed(rc_obs, x = DV, yobs = CFB) %>%
      simulated(rc_sim, ysim = CFB) %>%
      refcorrectCFB(
        lb = -100, yref = CFB, ypred = PRED_CFB, xref = DV, refdata = rc_ref,
        PRED_simdata = rc_sim_pred, IDV_refcorr = TRUE
      ),
    "PRED_refdata. must be a data.frame"
  )
})

test_that("refcorrect() with IDV_refcorr and xpred matches the PRED_simdata path", {
  run <- function(...) {
    observed(rc_obs, x = DV, yobs = DV) %>%
      simulated(rc_sim, ysim = DV) %>%
      refcorrect(
        refdata = rc_ref, yref = DV, ypred = PRED, xref = DV,
        IDV_refcorr = TRUE, ...
      ) %>%
      binning(bin = "ntile", nbins = 5) %>%
      vpcstats(qpred = c(0.1, 0.5, 0.9))
  }
  legacy <- run(PRED_simdata = rc_sim_pred, PRED_refdata = rc_ref_pred)
  new <- run(xpred = PRED)
  expect_equal(as.data.frame(new$stats), as.data.frame(legacy$stats))
})
