testthat::local_edition(3)

# Known bugs C6, C11 and C12. Unlike B1-B5 these are property tests: they need
# no hand calculation because they assert a property the result must have,
# whatever the numbers turn out to be.

# Bundled observed data (observations only) with a PRED column, and the first
# `nrep` replicates of the bundled simulated data.
kb_obs <- function() {
  obs <- data.table::copy(pmxvpc::obs_data)[MDV == 0]
  obs$PRED <- pmxvpc::sim_data[MDV == 0 & REP == 1, PRED]
  obs
}

kb_sim <- function(nrep = 5) {
  data.table::copy(pmxvpc::sim_data)[MDV == 0 & REP <= nrep]
}

test_that("known bug C6: binless() chooses the smoothing parameter at the minimum of the criterion", {
  # vpcstats() picks log-lambda per percentile by optimize() on the AIC-type
  # criterion of the quantile smoothing spline. That criterion is a jagged
  # step function of log-lambda, so optimize() stops at a local point and the
  # choice differs between machines. Whatever the search does, the chosen
  # value must not be beaten by any point of a fine grid over the interval.
  obs <- kb_obs()
  vpc <- observed(obs, x = TIME, y = DV) %>%
    simulated(kb_sim(), y = DV) %>%
    binless()
  vpc <- suppressWarnings(vpcstats(vpc))
  chosen <- vpc$llam.qpred
  expect_named(chosen, c("q0.05", "q0.5", "q0.95"))

  # The criterion exactly as binlessaugment() computes it, on the observed
  # data (x = TIME, y = DV). rqss() looks up qss() by name in the formula.
  qss <- quantreg::qss
  d <- data.frame(x = obs$TIME, y = obs$DV)
  criterion <- function(llam, tau) {
    suppressWarnings(AIC(
      quantreg::rqss(
        y ~ qss(x, lambda = exp(llam)),
        tau = tau, na.action = na.exclude, data = d
      ),
      k = -1
    ))
  }
  grid <- seq(0, 7, by = 0.05)
  taus <- c(q0.05 = 0.05, q0.5 = 0.5, q0.95 = 0.95)

  # excess = criterion at the chosen value minus the grid minimum (<= 0 when
  # the chosen value is at least as good as every grid point).
  excess <- vapply(names(taus), function(nm) {
    criterion(chosen[[nm]], taus[[nm]]) -
      min(vapply(grid, criterion, numeric(1), tau = taus[[nm]]))
  }, numeric(1))

  # One assertion on the worst percentile: which percentiles miss their
  # minimum depends on the machine (that is the bug), so a per-percentile
  # check passes by chance on some machines. On CI (30 Sep 2026) one of the
  # three landed on the minimum.
  expect_known_bug(
    expect_lte(
      max(excess), 1e-6,
      label = paste0(
        "largest excess criterion (",
        paste(names(excess), signif(excess, 4), sep = " = ", collapse = ", "),
        ")"
      )
    ),
    id = "C6"
  )
})

test_that("known bug C11: vpcstats() leaves the sim data of a BLQ-censored pcVPC unchanged", {
  obs <- kb_obs()
  sim <- kb_sim()
  obs$LLOQ <- 10
  sim$LLOQ <- 10
  vpc <- observed(obs, x = TIME, y = DV) %>%
    simulated(sim, y = DV) %>%
    censoring(blq = DV < LLOQ, lloq = LLOQ) %>%
    binning(bin = NTIME) %>%
    predcorrect(pred = PRED)
  before <- lapply(vpc[c("obs", "sim")], data.table::copy)

  res <- suppressWarnings(vpcstats(vpc))
  expect_s3_class(res, "tidyvpcobj")

  # The observed data is not touched today; this guards the fix.
  expect_named(vpc$obs, names(before$obs))
  expect_equal(vpc$obs, before$obs)

  # vpcstats() adds a `blq` column to the caller's sim data by reference.
  expect_known_bug(
    expect_named(vpc$sim, names(before$sim)),
    id = "C11"
  )
  expect_known_bug(
    expect_equal(vpc$sim, before$sim),
    id = "C11"
  )
})

test_that("known bug C11: vpcstats() leaves the sim data of a binless LOESS pcVPC unchanged", {
  obs <- kb_obs()
  vpc <- observed(obs, x = TIME, y = DV) %>%
    simulated(kb_sim(), y = DV) %>%
    predcorrect(pred = PRED) %>%
    binless(loess.ypc = TRUE)
  before <- lapply(vpc[c("obs", "sim")], data.table::copy)

  # Workaround for known bug B5: binless(loess.ypc = TRUE) fails with "object
  # 'obs' not found" unless a data frame `obs` with columns x and pred is
  # visible from the package namespace. Removed again on exit.
  assign("obs", data.frame(x = obs$TIME, pred = obs$PRED), envir = globalenv())
  withr::defer(rm("obs", envir = globalenv()))

  res <- suppressWarnings(vpcstats(vpc))
  expect_s3_class(res, "tidyvpcobj")

  # binlessfit() and .fitsim() add pred, l.ypc and the rqss fits to sim.
  expect_known_bug(
    expect_named(vpc$sim, names(before$sim)),
    id = "C11"
  )
})

test_that("known bug C12: a stratified continuous vpcplot(facet = TRUE) builds with a panel column per stratum", {
  vpc <- observed(kb_obs(), x = TIME, y = DV) %>%
    simulated(kb_sim(), y = DV) %>%
    stratify(~GENDER) %>%
    binning(bin = NTIME) %>%
    vpcstats()
  p <- suppressWarnings(vpcplot(vpc, facet = TRUE)) # ggplot2 "size" deprecation

  # Today: "`scale_id` must not contain any "NA"", because the strata names
  # are quoted and facet_grid() sees constants instead of variables.
  expect_known_bug(
    expect_no_error(ggplot2::ggplot_build(p)),
    id = "C12"
  )

  # The facet grid is one row per percentile and one column per stratum level
  # (3 x 2 panels). Kept separate so that a failing build gives a failed
  # expectation with the error message rather than aborting the test.
  built <- tryCatch(ggplot2::ggplot_build(p), error = function(e) e)
  panel_strata <- if (inherits(built, "error")) {
    conditionMessage(built)
  } else {
    sort(unique(as.character(built$layout$layout$GENDER)))
  }
  expect_known_bug(
    expect_equal(panel_strata, c("F", "M")),
    id = "C12"
  )
})

test_that("known bug C13: user lambda works for any stratification, matched by stratum", {
  # binlessfit() counts strata from the first stratification variable only
  # (2 for ~ GENDER + STUDY, which has 4 strata), so user lambda errors; and
  # getllam() assigns lambda columns by sorted position, not by stratum.
  # Correct behaviour: each stratum is fitted with its own lambda, so its
  # statistics equal an unstratified VPC of that stratum's data with the
  # same lambda. Columns here are named as names(o$strat.split) and given in
  # reverse order; if the fix settles on another naming scheme, adjust the
  # names, not the check.
  obs <- data.table::copy(pmxvpc::obs_data)[MDV == 0]
  sim <- data.table::copy(pmxvpc::sim_data)[MDV == 0 & REP <= 5]
  sim$GENDER <- rep(obs$GENDER, 5)
  sim$STUDY <- rep(obs$STUDY, 5)
  cols <- c("x", "qname", "y", "lo", "md", "hi")
  alone <- function(keep, lambda) {
    s <- suppressWarnings(
      observed(obs[keep], x = TIME, yobs = DV) %>%
        simulated(sim[rep(keep, 5)], ysim = DV) %>%
        binless(optimize = FALSE, lambda = lambda) %>%
        vpcstats()
    )$stats
    data.table::setorder(s[, cols, with = FALSE], qname, x)[]
  }
  within_stratum <- function(stats, keep) {
    s <- stats[keep, cols, with = FALSE]
    data.table::setorder(s, qname, x)[]
  }

  # Control, passes today: one stratification variable.
  v1 <- observed(obs, x = TIME, yobs = DV) %>%
    simulated(sim, ysim = DV) %>%
    stratify(~GENDER)
  lam1 <- data.frame(F = c(1, 3, 4), M = c(3, 5, 2))
  s1 <- suppressWarnings(
    binless(v1, optimize = FALSE, lambda = lam1) %>% vpcstats()
  )$stats
  expect_equal(
    within_stratum(s1, s1$GENDER == "F"), alone(obs$GENDER == "F", lam1$F),
    tolerance = 1e-10, ignore_attr = TRUE
  )

  # Two stratification variables.
  v2 <- observed(obs, x = TIME, yobs = DV) %>%
    simulated(sim, ysim = DV) %>%
    stratify(~ GENDER + STUDY)
  strata <- names(v2$strat.split)
  lam2 <- data.frame(
    setNames(lapply(seq_along(strata), function(k) c(1, 2, 3) + k / 4), strata),
    check.names = FALSE
  )[rev(strata)]
  res <- tryCatch(
    suppressWarnings(binless(v2, optimize = FALSE, lambda = lam2) %>% vpcstats()),
    error = function(e) e
  )
  expect_known_bug(
    expect_false(inherits(res, "error"), label = "stratified binless with user lambda errors"),
    id = "C13"
  )
  matches <- !inherits(res, "error") && all(vapply(strata, function(st) {
    key <- v2$strat.split[[st]][1, c("GENDER", "STUDY")]
    keep_s <- res$stats$GENDER == key$GENDER & res$stats$STUDY == key$STUDY
    keep_o <- obs$GENDER == key$GENDER & obs$STUDY == key$STUDY
    isTRUE(all.equal(
      within_stratum(res$stats, keep_s), alone(keep_o, lam2[[st]]),
      tolerance = 1e-10, check.attributes = FALSE
    ))
  }, logical(1)))
  expect_known_bug(
    expect_true(matches, label = "every stratum fitted with its own lambda"),
    id = "C13"
  )
})
