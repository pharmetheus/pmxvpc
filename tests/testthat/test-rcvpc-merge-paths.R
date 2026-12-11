# The merge of the simulated data with the reference data (and with the
# prediction data sets) in refcorrect() and refcorrectCFB(), for every way of
# supplying the predictions:
#   refcorrect():    ypred; IDV_refcorr with PRED_simdata; IDV_refcorr with xpred
#   refcorrectCFB(): PRED_simdata; IDV_refcorr with PRED_simdata; ypred;
#                    ypred and IDV_refcorr with PRED_simdata; ypred and xpred;
#                    xpred without ypred (xpred is not read)
# Each path has its current result pinned and its error messages checked.

testthat::local_edition(3)

rcm_data <- function(n_id = 8, times = c(1, 2, 4, 8), nrep = 6) {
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
  pred_sim <- sdata
  pred_sim$TIME <- sdata$TIME * 0.95
  pred_ref <- refdata
  pred_ref$TIME <- refdata$TIME * 1.1
  # The prediction of the independent variable as a column (xpred)
  # (not equal to the TIME of the prediction data sets, so that a path that
  # reads the wrong source gives another result)
  sdata$XP <- pred_sim$TIME * 1.05
  refdata$XP <- pred_ref$TIME * 0.9
  list(obs = obs, sim = sdata, ref = refdata, pred_sim = pred_sim, pred_ref = pred_ref)
}

# One runner per merge path; `data_sets` are the data sets the path reads
# besides simdata.
rcm_paths <- list(
  rc_ypred = list(
    data_sets = "refdata",
    run = function(o, d) {
      refcorrect(o, refdata = d$ref, yref = DV, xref = TIME, ypred = PRED)
    }
  ),
  rc_idv_pred_sets = list(
    data_sets = c("PRED_simdata", "refdata", "PRED_refdata"),
    run = function(o, d) {
      refcorrect(o,
        refdata = d$ref, yref = DV, xref = TIME, ypred = PRED,
        PRED_simdata = d$pred_sim, PRED_refdata = d$pred_ref,
        IDV_refcorr = TRUE
      )
    }
  ),
  rc_idv_xpred = list(
    data_sets = "refdata",
    run = function(o, d) {
      refcorrect(o,
        refdata = d$ref, yref = DV, xref = TIME, ypred = PRED, xpred = XP,
        IDV_refcorr = TRUE
      )
    }
  ),
  cfb_pred_sets = list(
    data_sets = c("PRED_simdata", "refdata", "PRED_refdata"),
    run = function(o, d) {
      refcorrectCFB(o,
        refdata = d$ref, yref = DV, xref = TIME,
        PRED_simdata = d$pred_sim, PRED_refdata = d$pred_ref, lb = -1
      )
    }
  ),
  cfb_idv_pred_sets = list(
    data_sets = c("PRED_simdata", "refdata", "PRED_refdata"),
    run = function(o, d) {
      refcorrectCFB(o,
        refdata = d$ref, yref = DV, xref = TIME,
        PRED_simdata = d$pred_sim, PRED_refdata = d$pred_ref, lb = -1,
        IDV_refcorr = TRUE
      )
    }
  ),
  cfb_ypred = list(
    data_sets = "refdata",
    run = function(o, d) {
      refcorrectCFB(o,
        refdata = d$ref, yref = DV, xref = TIME, ypred = PRED, lb = -1
      )
    }
  ),
  cfb_ypred_idv_pred_sets = list(
    data_sets = c("PRED_simdata", "refdata", "PRED_refdata"),
    run = function(o, d) {
      refcorrectCFB(o,
        refdata = d$ref, yref = DV, xref = TIME, ypred = PRED,
        PRED_simdata = d$pred_sim, PRED_refdata = d$pred_ref, lb = -1,
        IDV_refcorr = TRUE
      )
    }
  ),
  cfb_ypred_xpred = list(
    data_sets = "refdata",
    run = function(o, d) {
      refcorrectCFB(o,
        refdata = d$ref, yref = DV, xref = TIME, ypred = PRED, xpred = XP,
        lb = -1, IDV_refcorr = TRUE
      )
    }
  ),
  # xpred is not read when the prediction of the change from baseline comes
  # from the prediction data sets (no ypred): both predictions then do.
  cfb_xpred_without_ypred = list(
    data_sets = c("PRED_simdata", "refdata", "PRED_refdata"),
    run = function(o, d) {
      refcorrectCFB(o,
        refdata = d$ref, yref = DV, xref = TIME, xpred = XP,
        PRED_simdata = d$pred_sim, PRED_refdata = d$pred_ref, lb = -1,
        IDV_refcorr = TRUE
      )
    }
  )
)

rcm_run <- function(path, d) {
  o <- observed(d$obs, x = TIME, yobs = DV) %>%
    simulated(d$sim, ysim = DV)
  rcm_paths[[path]]$run(o, d)
}

rcm_pin <- function(o) {
  stats <- o %>%
    binning(bin = "breaks", breaks = c(0, 1.5, 3, 6, 12)) %>%
    vpcstats(qpred = c(0.1, 0.5, 0.9))
  list(
    obs = data.frame(ypc = o$obs$ypc, x = o$obs$x),
    sim = data.frame(ypc = o$sim$ypc, x = o$sim$x),
    stats = as.data.frame(stats$stats)
  )
}

test_that("current output of every merge path of refcorrect() and refcorrectCFB()", {
  d <- rcm_data()
  for (path in names(rcm_paths)) {
    expect_snapshot_value(
      rcm_pin(rcm_run(path, d)),
      style = "json2", tolerance = 1e-6
    )
  }
})

test_that("every merge path names the data set that has no row for a REP and REF", {
  for (path in names(rcm_paths)) {
    for (nm in rcm_paths[[path]]$data_sets) {
      d <- rcm_data()
      slot <- c(
        PRED_simdata = "pred_sim", refdata = "ref", PRED_refdata = "pred_ref"
      )[[nm]]
      d[[slot]] <- d[[slot]][!(d[[slot]]$REP == 3 & d[[slot]]$REF == 2), ]
      expect_error(
        rcm_run(path, d),
        paste0("1 of the 192 rows.*`", nm, "`.*REP 3, REF 2"),
        info = paste(path, nm)
      )
    }
  }
})

test_that("every merge path names the data set that has several rows for a REP and REF", {
  for (path in names(rcm_paths)) {
    for (nm in rcm_paths[[path]]$data_sets) {
      d <- rcm_data()
      slot <- c(
        PRED_simdata = "pred_sim", refdata = "ref", PRED_refdata = "pred_ref"
      )[[nm]]
      d[[slot]] <- rbind(d[[slot]], d[[slot]][1, ])
      expect_error(
        rcm_run(path, d),
        paste0("`", nm, "`.*several rows"),
        info = paste(path, nm)
      )
    }
  }
})
