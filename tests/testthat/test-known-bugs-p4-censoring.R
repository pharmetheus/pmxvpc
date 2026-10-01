testthat::local_edition(3)

# Known bugs PC1, PC5, RO6 (+PC3), PC4, AE8 and PC7 (the blanking rule):
# censoring statistics, with and without prediction correction, binned and
# binless. Expected values are derived by hand in the comments next to them,
# from toy data small enough to check on paper, or are properties the result
# must have whatever the fitted numbers are (binless). None was copied from
# output.
#
# quantile(type = 7) of sorted values v[1..n] at probability p:
#   h = (n - 1) * p, result = v[floor(h) + 1] + (h - floor(h)) * (v[floor(h) + 2] - v[floor(h) + 1])
#
# The simulated statistics use the defaults qpred = c(0.05, 0.5, 0.95) and
# conf.level = 0.9, so lo/md/hi are the 5th/50th/95th percentiles over the
# replicates (n = 3 replicates: h = 0.1, 1, 1.9).

# ---- Shared toy data for the prediction-corrected binned tests ----
#
# Two bins (TIME 1 and 2), three observations each, LLOQ = 2. PRED is
# constant within a bin, so mpred / pred = 1 and ypc = y: the correction is
# switched on but leaves every value unchanged.
#   observed bin 1: 1 (BLQ), 4, 6     observed bin 2: 5, 1 (BLQ), 8
pc_obs <- function() {
  obs <- data.table::data.table(
    TIME = rep(c(1, 2), each = 3),
    PRED = rep(c(4, 20), each = 3),
    DV = c(1, 4, 6, 5, 1, 8),
    LLOQ = 2
  )
  # A NONMEM-style BLQ flag carrying the observed record's status.
  obs$CENS <- as.integer(obs$DV < obs$LLOQ)
  obs
}

# Replicate r (shift s = r - 2, so s = -1, 0, 1), rows in observed order:
#   bin 1: 4 + s, 1 (BLQ), 6 + s       bin 2: 1 (BLQ), 5 + s, 8 + s
# The simulated BLQ values sit in other rows (2 and 4) than the observed ones
# (1 and 5). Censoring each simulated value by its own value leaves
#   bin 1: (4 + s, 6 + s)              bin 2: (5 + s, 8 + s)
# The sim table also carries the observed CENS flag, as a NONMEM simulation
# table would.
pc_sim <- function() {
  obs <- pc_obs()
  sim_rep <- function(s) c(4 + s, 1, 6 + s, 1, 5 + s, 8 + s)
  data.table::data.table(
    REP = rep(1:3, each = 6),
    TIME = rep(obs$TIME, 3),
    PRED = rep(obs$PRED, 3),
    DV = c(sim_rep(-1), sim_rep(0), sim_rep(1)),
    LLOQ = 2,
    CENS = rep(obs$CENS, 3)
  )
}

# Expected statistics after removing every BLQ record from the observed and
# the simulated data (PsN's convention for censoring with -predcorr).
# Every bin of every replicate then holds two values, a + s and b + s. Per
# replicate (n = 2, h = p):
#   q0.05 = a + s + 0.05 * (b - a), q0.5 = (a + b) / 2 + s, q0.95 = a + s + 0.95 * (b - a)
# and over the three replicates, for a per-replicate value q + s (n = 3):
#   lo (h = 0.1) = q - 1 + 0.1 * 1 = q - 0.9, md = q, hi (h = 1.9) = q + 0.9
# bin 1, (a, b) = (4, 6): q0.05 = 4.1,  q0.5 = 5,   q0.95 = 5.9
# bin 2, (a, b) = (5, 8): q0.05 = 5.15, q0.5 = 6.5, q0.95 = 7.85
# The observed data hold the same values with s = 0.
pc_q <- c(4.1, 5, 5.9, 5.15, 6.5, 7.85)
pc_expected <- data.frame(y = pc_q, lo = pc_q - 0.9, md = pc_q, hi = pc_q + 0.9)

# The y/lo/md/hi columns of a vpcstats() result, one row per bin and quantile.
stat_values <- function(x) as.data.frame(x$stats)[, c("y", "lo", "md", "hi")]

test_that("known bug PC1: with predcorrect(), BLQ declared in observed() gives the same statistics as BLQ declared in censoring()", {
  # The warnings set aside are known bug B4.
  via_censoring <- suppressWarnings(
    observed(pc_obs(), x = TIME, yobs = DV) %>%
      simulated(pc_sim(), ysim = DV) %>%
      censoring(blq = DV < LLOQ, lloq = LLOQ) %>%
      binning(bin = TIME) %>%
      predcorrect(pred = PRED) %>%
      vpcstats()
  )
  via_observed <- suppressWarnings(
    observed(pc_obs(), x = TIME, yobs = DV, blq = DV < LLOQ, lloq = LLOQ) %>%
      simulated(pc_sim(), ysim = DV) %>%
      binning(bin = TIME) %>%
      predcorrect(pred = PRED) %>%
      vpcstats()
  )

  # Control: the censoring() route removes the BLQ records from both sides
  # and gives the hand-calculated values today.
  expect_equal(stat_values(via_censoring), pc_expected)

  # Today the observed() route skips the removal (it is gated on the
  # censoring() expression): observed BLQ values are rank-censored at -Inf
  # on the corrected scale and simulated values are not censored at all.
  #   observed bin 1 (-Inf, 4, 6): q0.05 = NA, q0.5 = 4, q0.95 = 4 + 0.9 * 2 = 5.8
  #   simulated bin 1 (1, 4 + s, 6 + s): q0.05 = 1 + 0.1 * (3 + s), md = 1.3
  expect_known_bug(
    expect_equal(stat_values(via_observed), stat_values(via_censoring)),
    id = "PC1"
  )
})

test_that("known bug PC5: with predcorrect() and censoring(), each simulated value is censored by its own value", {
  # Layout 1: BLQ declared through a flag column. In the sim table the flag
  # holds the observed record's status (rows 1 and 5), not the simulated one.
  # The warnings set aside are known bug B4.
  via_flag <- suppressWarnings(
    observed(pc_obs(), x = TIME, yobs = DV) %>%
      simulated(pc_sim(), ysim = DV) %>%
      censoring(blq = CENS == 1, lloq = LLOQ) %>%
      binning(bin = TIME) %>%
      predcorrect(pred = PRED) %>%
      vpcstats()
  )

  # Layout 2: the simulated values are in column SIM and the sim table's DV
  # column holds the observed values, so `DV < LLOQ` evaluated in the sim
  # table is again the observed status.
  sim2 <- pc_sim()
  sim2$SIM <- sim2$DV
  sim2$DV <- rep(pc_obs()$DV, 3)
  via_other_column <- suppressWarnings(
    observed(pc_obs(), x = TIME, yobs = DV) %>%
      simulated(sim2, ysim = SIM) %>%
      censoring(blq = DV < LLOQ, lloq = LLOQ) %>%
      binning(bin = TIME) %>%
      predcorrect(pred = PRED) %>%
      vpcstats()
  )

  # Control: the observed side is censored correctly already.
  expect_equal(via_flag$stats$y, pc_q)
  expect_equal(via_other_column$stats$y, pc_q)

  # Today the simulated rows removed are rows 1 and 5 of each replicate (the
  # observed BLQ rows), which leaves bin 1 = (1, 6 + s), bin 2 = (1, 8 + s):
  # bin 1 q0.05 per replicate 1 + 0.05 * (5 + s), md 1.25 instead of 4.1.
  expect_known_bug(
    expect_equal(stat_values(via_flag), pc_expected),
    id = "PC5"
  )
  expect_known_bug(
    expect_equal(stat_values(via_other_column), pc_expected),
    id = "PC5"
  )
})

test_that("known bug AE8: with censoring() and predcorrect(), a bin where every value is BLQ is kept with NA statistics and a warning", {
  # Bin 1 as in the shared toy data; in bin 2 every observed and every
  # simulated value is below LLOQ = 2.
  obs <- data.table::data.table(
    TIME = rep(c(1, 2), each = 3),
    PRED = rep(c(4, 20), each = 3),
    DV = c(1, 4, 6, 1, 0.5, 1.5),
    LLOQ = 2
  )
  sim_rep <- function(s) c(4 + s, 1, 6 + s, 0.5, 1, 1.5)
  sim <- data.table::data.table(
    REP = rep(1:3, each = 6),
    TIME = rep(obs$TIME, 3),
    DV = c(sim_rep(-1), sim_rep(0), sim_rep(1)),
    LLOQ = 2
  )
  censored <- function() {
    observed(obs, x = TIME, yobs = DV) %>%
      simulated(sim, ysim = DV) %>%
      censoring(blq = DV < LLOQ, lloq = LLOQ) %>%
      binning(bin = TIME) %>%
      predcorrect(pred = PRED)
  }

  # Bin 1 is the shared toy data's bin 1 (4.1, 5, 5.9 and lo/md/hi = these
  # -/+ 0.9). Bin 2 has no value left after censoring, so all of its
  # statistics are NA, but the bin must still be there.
  expected <- data.frame(
    y = c(4.1, 5, 5.9, NA, NA, NA),
    lo = c(3.2, 4.1, 5, NA, NA, NA),
    md = c(4.1, 5, 5.9, NA, NA, NA),
    hi = c(5, 5.9, 6.8, NA, NA, NA)
  )
  # Any other warnings (known bug B4) are set aside.
  res <- suppressWarnings(vpcstats(censored()))

  # Today bin 2 is dropped from `stats`: 3 rows instead of 6.
  expect_known_bug(
    expect_equal(stat_values(res), expected),
    id = "AE8"
  )
  # Today nothing says that a bin was all censored.
  expect_known_bug(
    suppressWarnings(expect_warning(vpcstats(censored()), "censored")),
    id = "AE8"
  )
})

test_that("known bug PC7: with binned censoring and no correction, reported percentiles at or beyond the limits are NA", {
  # One bin, four observations, LLOQ = 2, ULOQ = 8.
  #   observed: 1 (BLQ), 4, 6, 9 (ALQ)
  obs <- data.table::data.table(
    TIME = 1,
    DV = c(1, 4, 6, 9),
    LLOQ = 2,
    ULOQ = 8
  )
  # Three replicates of four values (they are not censored, as in PsN):
  #   r1: 1, 3, 5, 7    r2: 3, 4, 6, 8    r3: 5, 6, 8, 10
  sim <- data.table::data.table(
    REP = rep(1:3, each = 4),
    TIME = 1,
    DV = c(1, 3, 5, 7, 3, 4, 6, 8, 5, 6, 8, 10),
    LLOQ = 2,
    ULOQ = 8
  )
  res <- observed(obs, x = TIME, yobs = DV) %>%
    simulated(sim, ysim = DV) %>%
    censoring(blq = DV < LLOQ, lloq = LLOQ, alq = DV > ULOQ, uloq = ULOQ) %>%
    binning(bin = TIME) %>%
    vpcstats()

  # Observed, with BLQ at -Inf and ALQ at +Inf: (-Inf, 4, 6, Inf), n = 4:
  #   q0.05 (h = 0.15) = -Inf -> NA
  #   q0.5  (h = 1.5)  = 4 + 0.5 * 2 = 5
  #   q0.95 (h = 2.85) = 6 + 0.85 * Inf = Inf -> NA
  # Control: the observed percentiles beyond the limits are NA already.
  expect_equal(res$stats$y, c(NA, 5, NA))

  # Simulated, per replicate (n = 4):
  #   q0.05 (h = 0.15): r1 1 + 0.15 * 2 = 1.3, r2 3 + 0.15 * 1 = 3.15, r3 5 + 0.15 * 1 = 5.15
  #   q0.5  (h = 1.5):  r1 3 + 0.5 * 2 = 4,    r2 4 + 0.5 * 2 = 5,      r3 6 + 0.5 * 2 = 7
  #   q0.95 (h = 2.85): r1 5 + 0.85 * 2 = 6.7, r2 6 + 0.85 * 2 = 7.7,   r3 8 + 0.85 * 2 = 9.7
  # over the replicates (n = 3, lo = v1 + 0.1 * (v2 - v1), md = v2,
  # hi = v2 + 0.9 * (v3 - v2)):
  #   q0.05: lo 1.3 + 0.1 * 1.85 = 1.485, md 3.15, hi 3.15 + 0.9 * 2 = 4.95
  #   q0.5:  lo 4 + 0.1 * 1 = 4.1,        md 5,    hi 5 + 0.9 * 2 = 6.8
  #   q0.95: lo 6.7 + 0.1 * 1 = 6.8,      md 7.7,  hi 7.7 + 0.9 * 2 = 9.5
  # 1.485 is below LLOQ = 2 and 9.5 is above ULOQ = 8, so both are NA; the
  # others are inside the limits and are reported. Today 1.485 and 9.5 are
  # reported as numbers.
  sim_values <- as.data.frame(res$stats)[, c("lo", "md", "hi")]
  expect_equal(sim_values$md, c(3.15, 5, 7.7))
  expect_known_bug(
    expect_equal(sim_values$lo, c(NA, 4.1, 6.8)),
    id = "PC7"
  )
  expect_known_bug(
    expect_equal(sim_values$hi, c(4.95, 6.8, NA)),
    id = "PC7"
  )
})

test_that("known bug PC7: with binless censoring and no correction, no reported percentile is at or below the LLOQ", {
  obs <- data.table::copy(pmxvpc::obs_data)[MDV == 0]
  sim <- data.table::copy(pmxvpc::sim_data)[MDV == 0 & REP <= 5]
  # The warnings set aside are quantreg's "tiny diagonals replaced".
  res <- suppressWarnings(
    observed(obs, x = TIME, yobs = DV) %>%
      simulated(sim, ysim = DV) %>%
      censoring(blq = DV < 50, lloq = 50) %>%
      binless(optimize = FALSE, lambda = c(3, 3, 3)) %>%
      vpcstats()
  )
  s <- as.data.frame(res$stats)
  # The number of reported (non-NA) values at or below the LLOQ.
  n_at_or_below <- function(v) sum(v <= s$lloq, na.rm = TRUE)

  # Control: the observed curve is masked below the LLOQ already.
  expect_equal(n_at_or_below(s$y), 0)

  # Today the simulated lo/md/hi are not masked: about 2200 of the 4950
  # values (550 x-points x 3 percentiles x lo/md/hi) are below 50, every
  # simulated value of the 5th percentile among them.
  expect_known_bug(
    expect_equal(n_at_or_below(c(s$lo, s$md, s$hi)), 0),
    id = "PC7"
  )
})

# ---- Stratified binless with an LLOQ that varies ----
#
# Two strata G = A, B with ten observations each at TIME 1..10. Every
# simulated value lies between 3 and 9 (3 + (7 * row) %% 6 + 0.1 * REP).
# The LLOQs are chosen so that every simulated value in stratum A is above
# its row's LLOQ and every one in stratum B is below it. Compared with its
# own row's LLOQ, then, the simulated cumulative proportion BLQ is 0 at every
# x in every replicate of A and 1 at every x in every replicate of B; the
# rqss() fit of a constant is that constant whatever the smoothing, so the
# simulated pctblq lo = md = hi = 0 in A and 1 in B.
# The observed data have one BLQ value in A and three in B, so the observed
# cumulative proportion is not constant.
strat_obs <- function(lloq) {
  data.table::data.table(
    TIME = rep(1:10, 2),
    G = rep(c("A", "B"), each = 10),
    DV = c(1, 5, 6, 3, 4, 5, 6, 3, 4, 5, 12, 4, 15, 13, 5, 14, 16, 3, 12, 11),
    LLOQ = lloq
  )
}

strat_sim <- function(obs, nrep = 5) {
  sim <- data.table::data.table(
    REP = rep(seq_len(nrep), each = nrow(obs)),
    TIME = rep(obs$TIME, nrep),
    G = rep(obs$G, nrep),
    LLOQ = rep(obs$LLOQ, nrep)
  )
  sim$DV <- 3 + (7 * seq_len(nrow(sim))) %% 6 + 0.1 * sim$REP
  sim
}

strat_pctblq <- function(obs) {
  observed(obs, x = TIME, yobs = DV) %>%
    simulated(strat_sim(obs), ysim = DV) %>%
    censoring(blq = DV < LLOQ, lloq = LLOQ) %>%
    stratify(~G) %>%
    binless(
      optimize = FALSE,
      lambda = data.frame(G_A = c(3, 3, 3), G_B = c(3, 3, 3))
    )
}

# The simulated pctblq per stratum, as the range of lo, md and hi over x.
# NULL (no result) stays NULL so that a missing result shows as such.
sim_pctblq_range <- function(x) {
  if (is.null(x)) {
    return(NULL)
  }
  p <- as.data.frame(x$pctblq)
  lapply(split(p[, c("lo", "md", "hi")], p$G), function(d) range(unlist(d)))
}

# 0 everywhere in stratum A, 1 everywhere in stratum B.
expected_strat_pctblq <- list(A = c(0, 0), B = c(1, 1))

test_that("known bug RO6: stratified binless compares each simulated value with the LLOQ of its own row", {
  # The LLOQ varies between strata only: 2 in A, 10 in B.
  obs <- strat_obs(lloq = rep(c(2, 10), each = 10))
  # Sanity check of the toy data: the simulated values against their own
  # row's LLOQ are all above in A and all below in B.
  sim <- strat_sim(obs)
  expect_equal(tapply(sim$DV < sim$LLOQ, sim$G, mean), c(A = 0, B = 1), ignore_attr = TRUE)

  res <- suppressWarnings(vpcstats(strat_pctblq(obs)))

  # Today the simulated LLOQ is recycled from the whole observed LLOQ vector
  # within each stratum, so replicates 2 and 4 of A get LLOQ 10 (all BLQ)
  # and replicates 1, 3 and 5 of B get LLOQ 2 (none BLQ): in both strata
  # lo = 0, md = 0, hi = 1.
  expect_known_bug(
    expect_equal(sim_pctblq_range(res), expected_strat_pctblq, tolerance = 1e-6),
    id = "RO6"
  )
})

test_that("known bug PC4: stratified binless with censoring works when the LLOQ varies within a stratum", {
  # The LLOQ alternates within each stratum: 2 and 2.5 in A (both below
  # every simulated value), 10 and 11 in B (both above every one).
  obs <- strat_obs(lloq = c(rep(c(2, 2.5), 5), rep(c(10, 11), 5)))
  sim <- strat_sim(obs)
  expect_equal(tapply(sim$DV < sim$LLOQ, sim$G, mean), c(A = 0, B = 1), ignore_attr = TRUE)

  res <- NULL
  # Today: "Join results in ... rows; more than ...", a cartesian join of
  # the observed fits with unique(stratum, LLOQ) pairs.
  expect_known_bug(
    expect_no_error(res <- suppressWarnings(vpcstats(strat_pctblq(obs)))),
    id = "PC4"
  )
  # Once it runs, the same property as RO6 must hold.
  expect_known_bug(
    expect_equal(sim_pctblq_range(res), expected_strat_pctblq, tolerance = 1e-6),
    id = "PC4"
  )
})
