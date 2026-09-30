testthat::local_edition(3)

# Known bugs in the censoring + prediction-correction block of vpcstats().
# Every expected value below is derived by hand in the comments next to it,
# from toy data small enough to check on paper. None was copied from output.
#
# quantile(type = 7) of sorted values v[1..n] at probability p:
#   h = (n - 1) * p, result = v[floor(h) + 1] + (h - floor(h)) * (v[floor(h) + 2] - v[floor(h) + 1])
#
# Throughout, PRED is constant within a bin, so mpred / pred = 1 and ypc = y:
# the prediction correction is switched on but leaves every value unchanged.
#
# The simulated statistics use the defaults qpred = c(0.05, 0.5, 0.95) and
# conf.level = 0.9, so lo/md/hi are the 5th/50th/95th percentiles over the
# replicates. The data are built so that after censoring every bin of every
# replicate holds two values, a + s and b + s, with the replicate shift
# s = -1, 0, 1. Then per replicate (n = 2, h = p):
#   q0.05 = a + s + 0.05 * (b - a), q0.5 = (a + b) / 2 + s, q0.95 = a + s + 0.95 * (b - a)
# and over the three replicates, for a per-replicate value q + s (n = 3, h = 2p):
#   lo (h = 0.1) = q - 1 + 0.1 * 1 = q - 0.9, md = q, hi (h = 1.9) = q + 0.9
# With bin 1 holding (a, b) = (4, 6) and bin 2 holding (a, b) = (5, 8):
#   bin 1: q0.05 = 4.1,  q0.5 = 5,   q0.95 = 5.9
#   bin 2: q0.05 = 5.15, q0.5 = 6.5, q0.95 = 7.85
expected_sim_stats <- data.frame(
  lo = c(4.1, 5, 5.9, 5.15, 6.5, 7.85) - 0.9,
  md = c(4.1, 5, 5.9, 5.15, 6.5, 7.85),
  hi = c(4.1, 5, 5.9, 5.15, 6.5, 7.85) + 0.9
)
# The observed data hold the same uncensored values, 4, 6 and 5, 8, so the
# observed percentiles are the per-replicate ones with s = 0.
expected_obs_y <- c(4.1, 5, 5.9, 5.15, 6.5, 7.85)

# The simulated lo/md/hi columns of a vpcstats() result, one row per bin and
# quantile (bin 1 q0.05, q0.5, q0.95, then bin 2).
sim_stats <- function(x) as.data.frame(x$stats)[, c("lo", "md", "hi")]

test_that("known bug C3: with BLQ and ALQ censoring and predcorrect(), each simulated row keeps its own ALQ flag", {
  # Two bins, four observations each. LLOQ = 2, ULOQ = 10.
  obs <- data.table::data.table(
    TIME = rep(c(1, 2), each = 4),
    PRED = rep(c(4, 20), each = 4),
    DV = c(1, 4, 6, 14, 1, 5, 8, 16),
    LLOQ = 2,
    ULOQ = 10
  )
  # Replicate r (shift s = r - 2), rows in observed order:
  #   bin 1: 4 + s, 1 (BLQ), 6 + s, 14 (ALQ)
  #   bin 2: 1 (BLQ), 5 + s, 16 (ALQ), 8 + s
  # The simulated BLQ/ALQ rows sit in other positions than the observed ones
  # (observed: rows 1, 5 BLQ and 4, 8 ALQ), so only the simulated rows' own
  # flags leave bin 1 = (4 + s, 6 + s) and bin 2 = (5 + s, 8 + s).
  sim_rep <- function(s) c(4 + s, 1, 6 + s, 14, 1, 5 + s, 16, 8 + s)
  sim <- data.table::data.table(
    REP = rep(1:3, each = 8),
    TIME = rep(obs$TIME, 3),
    DV = c(sim_rep(-1), sim_rep(0), sim_rep(1)),
    LLOQ = 2,
    ULOQ = 10
  )

  # The two "Column 'blq' does not exist to remove" warnings are known bug B4.
  res <- suppressWarnings(
    observed(obs, x = TIME, yobs = DV) %>%
      simulated(sim, ysim = DV) %>%
      censoring(blq = DV < LLOQ, lloq = LLOQ, alq = DV > ULOQ, uloq = ULOQ) %>%
      binning(bin = TIME) %>%
      predcorrect(pred = PRED) %>%
      vpcstats()
  )

  # Control: the observed side is censored correctly already.
  expect_equal(res$stats$y, expected_obs_y)

  # Today the BLQ block drops 2 rows per replicate from `sim` and the ALQ
  # block then recycles the full-length ALQ flags over the 18 rows left, so
  # the rows dropped as ALQ are replicate 1 row 6 (5 + s), replicate 2 rows 1
  # (4 + s) and 8 (8 + s), and replicate 3 row 4 (14); 14 and 16 stay in
  # replicate 1, 16 in replicate 2 and 3.
  expect_known_bug(
    expect_equal(sim_stats(res), expected_sim_stats),
    id = "C3"
  )
})

test_that("known bug C10: ALQ-only censoring with predcorrect() drops the simulated ALQ rows and computes the statistics", {
  # Two bins, three observations each; ULOQ = 10 censors DV 14 and 16.
  obs <- data.table::data.table(
    TIME = rep(c(1, 2), each = 3),
    PRED = rep(c(4, 20), each = 3),
    DV = c(4, 6, 14, 5, 8, 16),
    ULOQ = 10
  )
  # Replicate r (shift s = r - 2), rows in observed order:
  #   bin 1: 4 + s, 14 (ALQ), 6 + s
  #   bin 2: 16 (ALQ), 5 + s, 8 + s
  # Again the simulated ALQ rows sit elsewhere than the observed ones (rows 3
  # and 6). Removing them leaves the same values as in C3, so the same
  # expected statistics apply.
  sim_rep <- function(s) c(4 + s, 14, 6 + s, 16, 5 + s, 8 + s)
  sim <- data.table::data.table(
    REP = rep(1:3, each = 6),
    TIME = rep(obs$TIME, 3),
    DV = c(sim_rep(-1), sim_rep(0), sim_rep(1)),
    ULOQ = 10
  )

  # Today the warnings are "'x' is NULL so the result will be NULL", column
  # removal warnings (partly known bug B4) and one about a missing `repl`
  # column, all consequences of the empty simulated table.
  res <- suppressWarnings(
    observed(obs, x = TIME, yobs = DV) %>%
      simulated(sim, ysim = DV) %>%
      censoring(alq = DV > ULOQ, uloq = ULOQ) %>%
      binning(bin = TIME) %>%
      predcorrect(pred = PRED) %>%
      vpcstats()
  )

  # Control: the observed side is censored correctly already.
  expect_equal(res$stats$y, expected_obs_y)

  # Today every lo/md/hi is NA: without BLQ the simulated ALQ flags are never
  # set up, and `sim[!(alq)]` then keeps no rows.
  expect_known_bug(
    expect_equal(sim_stats(res), expected_sim_stats),
    id = "C10"
  )
})

test_that("known bug C2: pctblq and pctalq are reported with predcorrect(), as without it", {
  # Two bins, four observations each. LLOQ = 2, ULOQ = 10.
  obs <- data.table::data.table(
    TIME = rep(c(1, 2), each = 4),
    PRED = rep(c(4, 20), each = 4),
    DV = c(1, 4, 6, 12, 1, 1, 5, 15),
    LLOQ = 2,
    ULOQ = 10
  )
  # Three replicates with different numbers of censored rows per bin
  # (every bin of every replicate keeps at least one uncensored row).
  sim <- data.table::data.table(
    REP = rep(1:3, each = 8),
    TIME = rep(obs$TIME, 3),
    DV = c(
      3, 4, 6, 8, 3, 5, 7, 9, #      bin 1: 0 BLQ, 0 ALQ; bin 2: 0 BLQ, 0 ALQ
      1, 4, 6, 12, 1, 5, 11, 13, #   bin 1: 1 BLQ, 1 ALQ; bin 2: 1 BLQ, 2 ALQ
      1, 1, 6, 12, 1, 1, 1, 13 #     bin 1: 2 BLQ, 1 ALQ; bin 2: 3 BLQ, 1 ALQ
    ),
    LLOQ = 2,
    ULOQ = 10
  )
  # Percentages of the 4 rows in a bin, before any row is dropped.
  # Observed:  bin 1: 1 BLQ -> 25, 1 ALQ -> 25; bin 2: 2 BLQ -> 50, 1 ALQ -> 25.
  # Simulated, per replicate 1..3, and lo/md/hi over the replicates
  # (sorted v1 <= v2 <= v3: lo = v1 + 0.1 * (v2 - v1), md = v2, hi = v2 + 0.9 * (v3 - v2)):
  #   BLQ bin 1: 0, 25, 50 -> 2.5, 25, 47.5
  #   BLQ bin 2: 0, 25, 75 -> 2.5, 25, 70
  #   ALQ bin 1: 0, 25, 25 -> 2.5, 25, 25
  #   ALQ bin 2: 0, 50, 25 -> sorted 0, 25, 50 -> 2.5, 25, 47.5
  expected_pctblq <- data.frame(
    y = c(25, 50), lo = c(2.5, 2.5), md = c(25, 25), hi = c(47.5, 70)
  )
  expected_pctalq <- data.frame(
    y = c(25, 25), lo = c(2.5, 2.5), md = c(25, 25), hi = c(25, 47.5)
  )
  # The y/lo/md/hi columns of a pctblq/pctalq table, one row per bin; NULL
  # stays NULL so that a missing table shows as such.
  pct_values <- function(x) {
    if (is.null(x)) NULL else as.data.frame(x)[, c("y", "lo", "md", "hi")]
  }

  censored <- function() {
    observed(obs, x = TIME, yobs = DV) %>%
      simulated(sim, ysim = DV) %>%
      censoring(blq = DV < LLOQ, lloq = LLOQ, alq = DV > ULOQ, uloq = ULOQ) %>%
      binning(bin = TIME)
  }

  # Control: without correction the hand values are reported today.
  plain <- vpcstats(censored())
  expect_equal(pct_values(plain$pctblq), expected_pctblq)
  expect_equal(pct_values(plain$pctalq), expected_pctalq)

  # With correction the same percentages must be reported. The warnings set
  # aside are known bug B4.
  corrected <- suppressWarnings(
    vpcstats(predcorrect(censored(), pred = PRED))
  )
  # Today both are NULL: the censored rows are dropped from `obs` before
  # `any(obs$blq)` and `any(obs$alq)` are checked.
  expect_known_bug(
    expect_equal(pct_values(corrected$pctblq), expected_pctblq),
    id = "C2"
  )
  expect_known_bug(
    expect_equal(pct_values(corrected$pctalq), expected_pctalq),
    id = "C2"
  )
})
