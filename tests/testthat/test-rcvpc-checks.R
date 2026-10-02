# Input checks, deprecation and row alignment of refcorrect() and
# refcorrectCFB(). The data are a small self-contained simulation; REF is the
# observation index within a replicate.

rcc_data <- function(times = c(1, 2, 4, 8), n_id = 8, nrep = 6) {
  set.seed(20240601)
  obs <- data.frame(
    ID = rep(seq_len(n_id), each = length(times)),
    TIME = rep(times, n_id)
  )
  n <- nrow(obs)
  obs$PRED <- 10 * exp(-0.15 * obs$TIME) + 1
  obs$DV <- obs$PRED * exp(rnorm(n, 0, 0.3))
  obs$GRP <- rep(c("A", "B"), length.out = n)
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
  list(obs = obs, sim = sdata, ref = refdata, pred_sim = pred_sim, pred_ref = pred_ref)
}

rcc_run <- function(d, idv = FALSE, ...) {
  vpc <- observed(d$obs, x = TIME, yobs = DV) %>%
    simulated(d$sim, ysim = DV)
  if (idv) {
    refcorrect(
      vpc,
      refdata = d$ref, yref = DV, xref = TIME, ypred = PRED,
      PRED_simdata = d$pred_sim, PRED_refdata = d$pred_ref,
      IDV_refcorr = TRUE, ...
    )
  } else {
    refcorrect(vpc, refdata = d$ref, yref = DV, xref = TIME, ypred = PRED, ...)
  }
}

rcc_run_cfb <- function(d, idv = FALSE, ...) {
  observed(d$obs, x = TIME, yobs = DV) %>%
    simulated(d$sim, ysim = DV) %>%
    refcorrectCFB(
      refdata = d$ref, yref = DV, xref = TIME,
      PRED_simdata = d$pred_sim, PRED_refdata = d$pred_ref,
      lb = -1, IDV_refcorr = idv, ...
    )
}

test_that("refcorrect() and refcorrectCFB() run without warnings on complete data", {
  d <- rcc_data()
  expect_no_warning(rcc_run(d))
  expect_no_warning(rcc_run(d, idv = TRUE))
  expect_no_warning(rcc_run_cfb(d))
  expect_no_warning(rcc_run_cfb(d, idv = TRUE))
})

test_that("the obsdata argument is deprecated and warns when supplied", {
  d <- rcc_data()
  expect_warning(rcc_run(d, obsdata = d$obs), "obsdata.*deprecated")
  expect_warning(rcc_run_cfb(d, obsdata = d$obs), "obsdata.*deprecated")
  # The result is unaffected.
  ref <- rcc_run(d)
  res <- suppressWarnings(rcc_run(d, obsdata = d$obs))
  expect_equal(res$obs$ypc, ref$obs$ypc)
})

test_that("REP numbered from any value gives the results of REP numbered from 1", {
  d <- rcc_data()
  d2 <- d
  for (nm in c("sim", "ref", "pred_sim", "pred_ref")) d2[[nm]]$REP <- d2[[nm]]$REP + 4
  for (idv in c(FALSE, TRUE)) {
    expect_equal(rcc_run(d2, idv)$obs$ypc, rcc_run(d, idv)$obs$ypc)
    expect_equal(rcc_run(d2, idv)$sim$ypc, rcc_run(d, idv)$sim$ypc)
    expect_equal(rcc_run_cfb(d2, idv)$obs$ypc, rcc_run_cfb(d, idv)$obs$ypc)
    expect_equal(rcc_run_cfb(d2, idv)$sim$ypc, rcc_run_cfb(d, idv)$sim$ypc)
  }
})

test_that("REF need not increase with the row of the simulated data", {
  # Relabelling REF (here reversed) pairs the same rows, so nothing changes;
  # merge() alone would return the rows sorted by REF, i.e. in reverse order.
  d <- rcc_data()
  relabelled <- d
  for (nm in c("sim", "ref", "pred_sim", "pred_ref")) {
    relabelled[[nm]]$REF <- 33 - relabelled[[nm]]$REF
  }
  for (idv in c(FALSE, TRUE)) {
    expect_equal(rcc_run(relabelled, idv)$sim$ypc, rcc_run(d, idv)$sim$ypc)
    expect_equal(rcc_run(relabelled, idv)$obs$ypc, rcc_run(d, idv)$obs$ypc)
    expect_equal(rcc_run_cfb(relabelled, idv)$sim$ypc, rcc_run_cfb(d, idv)$sim$ypc)
    expect_equal(rcc_run_cfb(relabelled, idv)$obs$ypc, rcc_run_cfb(d, idv)$obs$ypc)
  }
})

test_that("the order of the rows of the reference data does not matter", {
  d <- rcc_data()
  set.seed(1)
  shuffled <- d
  shuffled$ref <- d$ref[sample(nrow(d$ref)), ]
  shuffled$pred_ref <- d$pred_ref[sample(nrow(d$pred_ref)), ]
  shuffled$pred_sim <- d$pred_sim[sample(nrow(d$pred_sim)), ]
  for (idv in c(FALSE, TRUE)) {
    expect_equal(rcc_run(shuffled, idv)$sim$ypc, rcc_run(d, idv)$sim$ypc)
    expect_equal(rcc_run(shuffled, idv)$obs$ypc, rcc_run(d, idv)$obs$ypc)
    expect_equal(rcc_run_cfb(shuffled, idv)$sim$ypc, rcc_run_cfb(d, idv)$sim$ypc)
    expect_equal(rcc_run_cfb(shuffled, idv)$obs$ypc, rcc_run_cfb(d, idv)$obs$ypc)
  }
})

test_that("REP and REF are checked in every data set, naming the data set", {
  for (nm in c("sim", "ref")) {
    for (col in c("REP", "REF")) {
      d <- rcc_data()
      d[[nm]][[col]] <- NULL
      expect_error(rcc_run(d), paste0("`", c(sim = "simdata", ref = "refdata")[[nm]], "`.*", col))
    }
  }
  d <- rcc_data()
  d$pred_ref$REF <- NULL
  expect_error(rcc_run(d, idv = TRUE), "PRED_refdata.*REF")
  expect_error(rcc_run_cfb(d), "PRED_refdata.*REF")
  d <- rcc_data()
  d$pred_sim$REP <- NULL
  expect_error(rcc_run(d, idv = TRUE), "PRED_simdata.*REP")
  expect_error(rcc_run_cfb(d), "PRED_simdata.*REP")
  # The PRED data sets are only needed with IDV_refcorr = TRUE.
  d$pred_sim <- NULL
  d$pred_ref <- NULL
  expect_s3_class(rcc_run(d), "tidyvpcobj")
  expect_error(rcc_run(d, idv = TRUE), "PRED_simdata")
})

test_that("a REP/REF combination missing from a data set is an error naming it", {
  d <- rcc_data()
  d$ref <- d$ref[!(d$ref$REP == 3 & d$ref$REF == 2), ]
  expect_error(rcc_run(d), "1 of the 192 rows.*`refdata`.*REP 3, REF 2")
  d <- rcc_data()
  d$pred_ref <- d$pred_ref[d$pred_ref$REP != 6, ]
  expect_error(rcc_run_cfb(d), "`PRED_refdata`")
  d <- rcc_data()
  d$ref <- rbind(d$ref, d$ref[1, ])
  expect_error(rcc_run(d), "`refdata`.*several rows")
})

test_that("simdata must match the simulated data of the object", {
  d <- rcc_data()
  vpc <- observed(d$obs, x = TIME, yobs = DV) %>%
    simulated(d$sim, ysim = DV)
  expect_error(
    refcorrect(vpc, refdata = d$ref, yref = DV, xref = TIME, ypred = PRED, simdata = d$sim[-1, ]),
    "`simdata` has 191 rows.*has 192"
  )
  bad <- d$sim
  bad$REP[1] <- 2
  expect_error(
    refcorrect(vpc, refdata = d$ref, yref = DV, xref = TIME, ypred = PRED, simdata = bad),
    "REP in `simdata`"
  )
})

test_that("without IDV correction x is left alone", {
  d <- rcc_data()
  nrep <- 6
  for (o in list(rcc_run(d), rcc_run_cfb(d))) {
    expect_equal(o$obs$x, d$obs$TIME)
    expect_equal(o$sim$x, rep(d$obs$TIME, nrep))
  }
})

test_that("IDV_refcorr = TRUE removes x == 0 rows from every component", {
  d <- rcc_data(times = c(0, 1, 2, 4, 8))
  n <- nrow(d$obs)
  for (fn in list(rcc_run, rcc_run_cfb)) {
    vpc <- observed(d$obs, x = TIME, yobs = DV, pred = PRED) %>%
      simulated(d$sim, ysim = DV) %>%
      stratify(~GRP)
    o <- if (identical(fn, rcc_run)) {
      refcorrect(
        vpc,
        refdata = d$ref, yref = DV, xref = TIME, ypred = PRED,
        PRED_simdata = d$pred_sim, PRED_refdata = d$pred_ref, IDV_refcorr = TRUE
      )
    } else {
      refcorrectCFB(
        vpc,
        refdata = d$ref, yref = DV, xref = TIME,
        PRED_simdata = d$pred_sim, PRED_refdata = d$pred_ref, IDV_refcorr = TRUE
      )
    }
    kept <- d$obs$TIME != 0
    expect_equal(nrow(o$obs), sum(kept))
    expect_equal(nrow(o$sim), sum(kept) * 6)
    expect_equal(nrow(o$data), sum(kept))
    expect_equal(nrow(o$strat), sum(kept))
    expect_equal(nrow(o$simdata), sum(kept) * 6)
    expect_equal(length(o$pred), sum(kept))
    expect_equal(o$data$ID, d$obs$ID[kept])
    expect_equal(o$pred, d$obs$PRED[kept])
    expect_equal(o$strat$GRP, d$obs$GRP[kept])
    expect_equal(o$obs$y, d$obs$DV[kept])
  }
  # The input object is untouched.
  expect_equal(nrow(d$obs), n)
})

test_that("a zero reference IDV prediction gives a finite x", {
  d <- rcc_data()
  d$pred_ref$TIME[d$pred_ref$REF == 5] <- 0
  for (o in list(rcc_run(d, idv = TRUE), rcc_run_cfb(d, idv = TRUE))) {
    expect_true(all(is.finite(o$obs$x)))
    expect_true(all(is.finite(o$sim$x)))
  }
})

test_that("refcorrectCFB() warns, with a count, about values at or below lb", {
  d <- rcc_data()
  d$sim$DV[d$sim$REP == 3 & d$sim$REF == 5] <- -1.5
  d$ref$DV[d$ref$REP == 2 & d$ref$REF == 7] <- -1
  expect_warning(rcc_run_cfb(d), "2 simulated or reference value")
})

test_that("IDV_refcorr = TRUE stops when the independent variable does not vary between replicates", {
  const_time <- function(data) {
    # the same TIME in every replicate (as in a nominal time variable)
    data$TIME <- rep(data$TIME[data$REP == 1], times = max(data$REP))
    data
  }
  d <- rcc_data()
  # sanity: varying TIME is accepted
  expect_error(rcc_run(d, idv = TRUE), NA)
  # the reference IDV is the same in every replicate; or the corrected
  # simulated IDV is (simulated TIME and both predictions are)
  cases <- list(ref = "ref", sim = c("sim", "pred_sim", "pred_ref"))
  for (case in names(cases)) {
    dd <- d
    for (what in cases[[case]]) dd[[what]] <- const_time(dd[[what]])
    expect_error(rcc_run(dd, idv = TRUE), "`TIME`.*standard deviation", info = case)
    expect_error(rcc_run_cfb(dd, idv = TRUE), "`TIME`.*standard deviation", info = case)
  }
  # without IDV_refcorr the variable is not used
  dd <- d
  dd$sim <- const_time(dd$sim)
  expect_error(rcc_run(dd), NA)
})
