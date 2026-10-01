testthat::local_edition(3)

# Every expected value below is derived by hand in the comments next to it,
# from toy data small enough to check on paper. None was copied from output.
#
# quantile(type = 7) of sorted values v[1..n] at probability p:
#   h = (n - 1) * p, result = v[floor(h) + 1] + (h - floor(h)) * (v[floor(h) + 2] - v[floor(h) + 1])

# Run `expr`, collecting the messages of any warnings it raises. Returns
# list(value, warnings); `value` is the condition object if `expr` errors, so
# an error is kept and reported rather than swallowed.
collect_warnings <- function(expr) {
  msgs <- character()
  value <- tryCatch(
    withCallingHandlers(expr, warning = function(w) {
      msgs <<- c(msgs, conditionMessage(w))
      invokeRestart("muffleWarning")
    }),
    error = function(e) e
  )
  list(value = value, warnings = msgs)
}

# The value to compare against an expectation: the error message if `x` is an
# error (so a failure shows why), otherwise `f(x)`.
value_or_error <- function(x, f) {
  if (inherits(x, "error")) conditionMessage(x) else f(x)
}

test_that("known bug B1: npde() numbers the replicates 1..nrep in the order of the simulated data", {
  # 3 individuals x 2 observations; 4 replicates stacked in replicate order.
  obs <- data.table::data.table(
    ID = c(1, 1, 2, 2, 3, 3),
    TIME = c(1, 2, 1, 2, 1, 2),
    DV = 10 * (1:6) + 1 # 11, 21, ..., 61
  )
  # Replicate r, observation row j: DV = 10 * j + e[r], where the deviation
  # e depends on the observation time only:
  #   TIME 1: e = -2, 0, 2, 0 for r = 1..4 (mean 0)
  #   TIME 2: e =  1, -1, -1, 1 for r = 1..4 (mean 0)
  # Within an individual the 2 x 2 covariance of the replicates is
  # [8/3, -4/3; -4/3, 4/3], positive definite, so the decorrelation works.
  e_time1 <- c(-2, 0, 2, 0)
  e_time2 <- c(1, -1, -1, 1)
  sim <- data.table::data.table(
    ID = rep(obs$ID, 4),
    TIME = rep(obs$TIME, 4),
    REP = rep(1:4, each = 6),
    DV = rep(10 * (1:6), 4) + as.vector(sapply(1:4, function(r) rep(c(e_time1[r], e_time2[r]), 3)))
  )

  # Today npde() also warns "first element used of 'length.out' argument"
  # (rep(..., len = nrow(NULL))); those warnings are set aside here.
  res <- suppressWarnings(
    observed(obs, x = NULL, y = DV) %>%
      simulated(sim, y = DV) %>%
      npde(id = ID)
  )

  # The simulated rows are replicate 1 (rows 1-6), replicate 2 (rows 7-12), ...
  expect_equal(res$npdesim$iter, rep(1:4, each = 6))

  # npd of an observation is qnorm(pd), pd = share of its 4 simulated values
  # below the observed one. Observed - 10 * j = 1 for every row, so:
  #   TIME 1: e < 1 for -2, 0, 0 -> pd = 3/4
  #   TIME 2: e < 1 for -1, -1   -> pd = 2/4
  expect_equal(res$npdeobs$npd, qnorm(rep(c(0.75, 0.5), 3)))
})

test_that("known bug B2: predcorrect() before binning() corrects with the per-bin median PRED", {
  # Two bins (TIME 1 and TIME 10), three observations each.
  obs <- data.table::data.table(
    TIME = rep(c(1, 10), each = 3),
    PRED = c(2, 4, 8, 10, 20, 40),
    DV = c(3, 4, 6, 30, 10, 20)
  )
  # Replicate 1: DV = PRED; replicate 2: DV = 2 * PRED.
  sim <- data.table::data.table(
    REP = rep(1:2, each = 6),
    TIME = rep(obs$TIME, 2),
    DV = c(obs$PRED, 2 * obs$PRED)
  )

  # Per-bin median PRED: bin 1 median(2, 4, 8) = 4; bin 10 median(10, 20, 40) = 20.
  # (The whole-data median, median(2, 4, 8, 10, 20, 40) = 9, is the bug.)
  # ypc = (mpred / pred) * y:
  #   obs bin 1:  4/2 * 3 = 6,    4/4 * 4 = 4,   4/8 * 6 = 3
  #   obs bin 10: 20/10 * 30 = 60, 20/20 * 10 = 10, 20/40 * 20 = 10
  #   sim rep 1 (y = pred):     mpred        -> 4, 4, 4, 20, 20, 20
  #   sim rep 2 (y = 2 * pred): 2 * mpred    -> 8, 8, 8, 40, 40, 40
  expected_obs_ypc <- c(6, 4, 3, 60, 10, 10)
  expected_sim_ypc <- c(4, 4, 4, 20, 20, 20, 8, 8, 8, 40, 40, 40)
  # Observed median ypc per bin: median(6, 4, 3) = 4; median(60, 10, 10) = 10.
  expected_median <- c(4, 10)

  # Reference order: binning() then predcorrect(). This already works and
  # confirms the hand calculation.
  binned_first <- observed(obs, x = TIME, y = DV) %>%
    simulated(sim, y = DV) %>%
    binning(bin = TIME) %>%
    predcorrect(pred = PRED) %>%
    vpcstats()
  expect_equal(binned_first$obs$ypc, expected_obs_ypc)
  expect_equal(binned_first$sim$ypc, expected_sim_ypc)
  expect_equal(binned_first$stats[qname == "q0.5", y], expected_median)

  # Order under test: predcorrect() then binning(). Must give the same.
  pc_first <- observed(obs, x = TIME, y = DV) %>%
    simulated(sim, y = DV) %>%
    predcorrect(pred = PRED) %>%
    binning(bin = TIME) %>%
    vpcstats()
  expect_equal(pc_first$obs$ypc, expected_obs_ypc)
  expect_equal(pc_first$sim$ypc, expected_sim_ypc)
  expect_equal(pc_first$stats[qname == "q0.5", y], expected_median)
})

test_that("known bug B3: rows with PRED <= 0 get an NA correction and a warning with the row count", {
  # --- Binned path: predcorrect() ---------------------------------------
  # Bin 1 (TIME 1) holds the PRED = -1 and PRED = 0 rows; bin 10 is all positive.
  obs <- data.table::data.table(
    TIME = rep(c(1, 10), c(7, 3)),
    PRED = c(-1, 0, 2, 5, 5, 5, 10, 10, 20, 40),
    DV = c(3, 1, 4, 2, 6, 8, 12, 5, 6, 8)
  )
  # Replicate 1: DV as observed; replicate 2: twice the observed DV.
  sim <- data.table::data.table(
    REP = rep(1:2, each = 10),
    TIME = rep(obs$TIME, 2),
    DV = c(obs$DV, 2 * obs$DV)
  )
  binned <- observed(obs, x = TIME, y = DV) %>%
    simulated(sim, y = DV) %>%
    binning(bin = TIME)

  # Median PRED in bin 1 is 5 whether or not the PRED <= 0 rows take part:
  #   all 7:        -1, 0, 2, 5, 5, 5, 10 -> 4th value = 5
  #   PRED > 0 (5): 2, 5, 5, 5, 10        -> 3rd value = 5
  # so the expectation does not depend on that choice. Bin 10: median = 20.
  # ypc = (mpred / pred) * y, NA where PRED <= 0:
  #   bin 1:  NA, NA, 5/2 * 4 = 10, 5/5 * 2 = 2, 6, 8, 5/10 * 12 = 6
  #   bin 10: 20/10 * 5 = 10, 20/20 * 6 = 6, 20/40 * 8 = 4
  # (Today: 5/-1 * 3 = -15 and 5/0 * 1 = Inf.)
  expected_obs_ypc <- c(NA, NA, 10, 2, 6, 8, 6, 10, 6, 4)
  # Replicate 1 has y = observed y, replicate 2 has y = 2 * observed y.
  expected_sim_ypc <- c(expected_obs_ypc, 2 * expected_obs_ypc)

  # Two observation rows have PRED <= 0, so the warning must state "2".
  expect_warning(predcorrect(binned, pred = PRED), "\\b2\\b")
  corrected <- suppressWarnings(predcorrect(binned, pred = PRED))
  expect_equal(corrected$obs$ypc, expected_obs_ypc)
  expect_equal(corrected$sim$ypc, expected_sim_ypc)

  # The log scale subtracts, so PRED <= 0 is legitimate there: no NA, no
  # warning. ypc = (mpred - pred) + y:
  #   bin 1 (mpred 5):   5+1+3 = 9, 5-0+1 = 6, 5-2+4 = 7, 2, 6, 8, 5-10+12 = 7
  #   bin 10 (mpred 20): 20-10+5 = 15, 6, 20-40+8 = -12
  expect_no_warning(
    log_corrected <- predcorrect(binned, pred = PRED, log = TRUE)
  )
  expect_equal(log_corrected$obs$ypc, c(9, 6, 7, 2, 6, 8, 7, 15, 6, -12))

  # --- LOESS path: binless(loess.ypc = TRUE) ------------------------------
  # PRED = TIME - 2 is linear in TIME: -1, 0, 1, ..., 8. A local quadratic
  # LOESS fit reproduces a linear function exactly, so lpred = pred at every
  # row (also if the PRED <= 0 rows are left out of the fit), and
  # l.ypc = (lpred / pred) * y = y for PRED > 0 and NA for the two rows with
  # PRED <= 0.
  lobs <- data.table::data.table(TIME = 1:10, PRED = (1:10) - 2)
  lobs[, DV := c(3, 5, 4, 6, 5, 7, 6, 8, 7, 9)]
  lsim <- data.table::data.table(
    REP = rep(1:3, each = 10),
    TIME = rep(lobs$TIME, 3),
    DV = rep(lobs$DV, 3) + rep(-1:1, each = 10) * rep((1:10) %% 3, 3)
  )
  # predcorrect() warns about the PRED <= 0 rows; the LOESS step that follows
  # recomputes the correction quietly, so the warning is collected over the
  # whole pipeline and there must be exactly one.
  lres <- collect_warnings(
    observed(lobs, x = TIME, y = DV) %>%
      simulated(lsim, y = DV) %>%
      predcorrect(pred = PRED) %>%
      binless(loess.ypc = TRUE) %>%
      vpcstats()
  )
  # An error (known bug B5 below) appears as the "actual" value.
  expect_equal(
    value_or_error(lres$value, function(x) x$obs$l.ypc),
    c(NA, NA, lobs$DV[3:10])
  )
  # A warning about PRED that states the two affected observation rows.
  pred_warnings <- grep("pred", lres$warnings, ignore.case = TRUE, value = TRUE)
  expect_length(pred_warnings, 1)
  expect_match(pred_warnings, "\\b2\\b")
})

test_that("a bad PRED is warned about once: by predcorrect(), not again by binning() or binless()", {
  obs <- data.table::data.table(
    TIME = rep(c(1, 10), c(7, 3)),
    PRED = c(-1, NA, 2, 5, 5, 5, 10, 10, 20, 40),
    DV = c(3, 1, 4, 2, 6, 8, 12, 5, 6, 8)
  )
  sim <- data.table::data.table(
    REP = rep(1:3, each = 10),
    TIME = rep(obs$TIME, 3),
    DV = rep(obs$DV, 3) + rep(-1:1, each = 10) * rep((1:10) %% 3, 3)
  )
  base <- observed(obs, x = TIME, y = DV) %>% simulated(sim, y = DV)
  n_pred_warnings <- function(expr) {
    w <- collect_warnings(expr)$warnings
    sum(grepl("PRED", w))
  }

  # predcorrect() first, then the bins
  expect_equal(
    n_pred_warnings(base %>% predcorrect(pred = PRED) %>% binning(bin = TIME)),
    1
  )
  # bins first: predcorrect() is the only place the correction is computed
  expect_equal(
    n_pred_warnings(base %>% binning(bin = TIME) %>% predcorrect(pred = PRED)),
    1
  )
  # predcorrect() then the LOESS correction of binless(), before or after
  expect_equal(
    n_pred_warnings(
      base %>% predcorrect(pred = PRED) %>%
        binless(optimize = FALSE, lambda = c(2, 2, 2)) %>% vpcstats()
    ),
    1
  )
  expect_equal(
    n_pred_warnings(
      base %>% binless(optimize = FALSE, lambda = c(2, 2, 2)) %>%
        predcorrect(pred = PRED) %>% vpcstats()
    ),
    1
  )
})

test_that("known bug B4: an ALQ-censored pcVPC leaves the binned object untouched and warns about nothing", {
  # Two bins, four observations each; ULOQ = 10 censors DV 12 and DV 15.
  obs <- data.table::data.table(
    TIME = rep(c(1, 10), each = 4),
    PRED = rep(c(4, 20), each = 4),
    DV = c(1, 3, 5, 12, 1, 5, 8, 15),
    LLOQ = 2,
    ULOQ = 10
  )
  sim <- data.table::data.table(
    REP = rep(1:3, each = 8),
    TIME = rep(obs$TIME, 3),
    DV = rep(obs$DV, 3) + rep(c(-1, 0, 1), each = 8),
    LLOQ = 2,
    ULOQ = 10
  )

  # Plain VPC statistics of the observed data. An ALQ value enters the
  # quantile as Inf and a quantile that lands on it is reported as NA:
  #   bin 1:  1, 3, 5, Inf -> q0.05 h = 0.15: 1 + 0.15 * 2 = 1.3
  #                           q0.5  h = 1.5:  3 + 0.5 * 2  = 4
  #                           q0.95 h = 2.85: 5 + 0.85 * Inf -> NA
  #   bin 10: 1, 5, 8, Inf -> 1 + 0.15 * 4 = 1.6, 5 + 0.5 * 3 = 6.5, NA
  expected_y <- c(1.3, 4, NA, 1.6, 6.5, NA)

  base <- observed(obs, x = TIME, y = DV) %>%
    simulated(sim, y = DV) %>%
    censoring(alq = DV > ULOQ, uloq = ULOQ) %>%
    binning(bin = TIME)

  # Control: before any pcVPC, the plain VPC gives the hand values.
  expect_equal(vpcstats(base)$stats$y, expected_y)

  # A pcVPC from the same binned object (its other warnings are not the
  # subject here). The ALQ block adds an `alq` column to the shared bin table
  # by reference and then removes `blq` instead of `alq`.
  pcvpc <- suppressWarnings(base %>% predcorrect(pred = PRED) %>% vpcstats())
  expect_named(base$.stratbin, "bin")

  # So the plain VPC from the same object, repeated, must still give the
  # hand values. Today it errors on the leftover `alq` column.
  again <- tryCatch(vpcstats(base), error = function(e) e)
  expect_equal(value_or_error(again, function(x) x$stats$y), expected_y)

  # With BLQ and ALQ censoring combined, the same two lines try to remove a
  # `blq` column that the BLQ block has already removed, and data.table warns
  # "Column 'blq' does not exist to remove" twice. Correct behaviour: no warning.
  both <- observed(obs, x = TIME, y = DV) %>%
    simulated(sim, y = DV) %>%
    censoring(blq = DV < LLOQ, lloq = LLOQ, alq = DV > ULOQ, uloq = ULOQ) %>%
    binning(bin = TIME) %>%
    predcorrect(pred = PRED)
  both_res <- collect_warnings(vpcstats(both))
  expect_equal(both_res$warnings, character())
})

test_that("known bug B5: binless(loess.ypc = TRUE) runs and corrects with the LOESS fit of PRED", {
  # Same construction as the LOESS part of B3, with PRED = TIME + 1 > 0 at
  # every row. lpred = pred exactly (linear PRED), so l.ypc = y.
  lobs <- data.table::data.table(TIME = 1:10, PRED = (1:10) + 1)
  lobs[, DV := c(3, 5, 4, 6, 5, 7, 6, 8, 7, 9)]
  lsim <- data.table::data.table(
    REP = rep(1:3, each = 10),
    TIME = rep(lobs$TIME, 3),
    DV = rep(lobs$DV, 3) + rep(-1:1, each = 10) * rep((1:10) %% 3, 3)
  )
  res <- tryCatch(
    suppressWarnings(
      observed(lobs, x = TIME, y = DV) %>%
        simulated(lsim, y = DV) %>%
        predcorrect(pred = PRED) %>%
        binless(loess.ypc = TRUE) %>%
        vpcstats()
    ),
    error = function(e) e
  )
  # Before the fix: "object 'obs' not found". .autoloess() refitted with
  # update(fit, span = ...), which re-evaluated `data = obs` in its own frame.
  expect_equal(value_or_error(res, function(x) x$obs$l.ypc), lobs$DV)
})
