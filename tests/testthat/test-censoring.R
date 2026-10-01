test_that("censoring output is valid", {
  # The below are a tests that check for valid stratification operations and blq/alq output
  obs_data <- as.data.table(pmxvpc::obs_data)
  sim_data <- as.data.table(pmxvpc::sim_data)

  # Subest MDV = 0
  obs_data <- obs_data[MDV == 0]
  sim_data <- sim_data[MDV == 0]

  # Add LLOQ
  obs_data$LLOQ <- obs_data[, ifelse(STUDY == "Study A", 50, 25)]

  # Assign observed and simulated data to tidyvpc object
  vpc <- observed(obs_data, x = TIME, yobs = DV)

  vpc <- simulated(vpc, sim_data, ysim = DV)

  vpc <- censoring(vpc, blq = DV < LLOQ, lloq = LLOQ)

  vpc <- stratify(vpc, ~STUDY)

  vpc <- binning(vpc, bin = NTIME)

  vpc <- vpcstats(vpc, qpred = c(0.1, 0.5, 0.9))

  # Generate logical for blq in observed data
  obs_strat_blq <- obs_data[, num_blq := ifelse(DV < LLOQ, TRUE, FALSE), by = STUDY]
  # Check sum of TRUE logicals in obs_strat_
  testthat::expect_equal(sum(vpc$obs$blq), sum(obs_strat_blq$num_blq))

  vpc <- observed(obs_data, x = TIME, yobs = DV)

  vpc <- simulated(vpc, sim_data, ysim = DV)

  vpc <- censoring(vpc, alq = DV > LLOQ, uloq = LLOQ)

  vpc <- stratify(vpc, ~STUDY)

  vpc <- binning(vpc, bin = NTIME)

  vpc <- vpcstats(vpc, qpred = c(0.1, 0.5, 0.9))

  # Generate logical for blq in observed data
  obs_strat_alq <- obs_data[, num_alq := ifelse(DV > LLOQ, TRUE, FALSE), by = STUDY]
  # Check sum of TRUE logicals in obs_strat_
  testthat::expect_equal(sum(vpc$obs$alq), sum(obs_strat_alq$num_alq))
})

test_that("without correction, a percentile exactly on a limit is NA", {
  # One bin, LLOQ = 3, ULOQ = 7. Observed 1 (BLQ), 4, 6, 8 (ALQ).
  obs <- data.table::data.table(TIME = 1, DV = c(1, 4, 6, 8), LLOQ = 3, ULOQ = 7)
  # Three identical replicates 3, 3, 7, 7, so lo = md = hi = the replicate's
  # percentile (n = 4): q0.05 (h = 0.15) = 3, q0.5 (h = 1.5) = 5,
  # q0.95 (h = 2.85) = 7. 3 is on the LLOQ and 7 on the ULOQ: both NA.
  sim <- data.table::data.table(
    REP = rep(1:3, each = 4), TIME = 1, DV = rep(c(3, 3, 7, 7), 3)
  )
  res <- observed(obs, x = TIME, yobs = DV) %>%
    simulated(sim, ysim = DV) %>%
    censoring(blq = DV < LLOQ, lloq = LLOQ, alq = DV > ULOQ, uloq = ULOQ) %>%
    binning(bin = TIME) %>%
    vpcstats()
  expect_equal(res$stats$md, c(NA, 5, NA))
  # Observed (-Inf, 4, 6, Inf): q0.5 = 4 + 0.5 * 2 = 5, the others NA.
  expect_equal(res$stats$y, c(NA, 5, NA))
})

test_that("without correction, a limit that varies within a bin blanks at the strictest one", {
  # One bin; LLOQ 2 for the first two rows, 3 for the last two. Only the
  # observed 1 is BLQ. The strictest LLOQ of the bin is 3.
  obs <- data.table::data.table(TIME = 1, DV = c(1, 4, 6, 8), LLOQ = c(2, 2, 3, 3))
  # Identical replicates 2.5, 3.5, 5, 7 (n = 4):
  #   q0.05 = 2.5 + 0.15 * 1 = 2.65, q0.5 = (3.5 + 5) / 2 = 4.25,
  #   q0.95 = 5 + 0.85 * 2 = 6.7.
  # 2.65 is above the lower LLOQ (2) but below the strictest (3): NA.
  sim <- data.table::data.table(
    REP = rep(1:3, each = 4), TIME = 1, DV = rep(c(2.5, 3.5, 5, 7), 3)
  )
  res <- observed(obs, x = TIME, yobs = DV) %>%
    simulated(sim, ysim = DV) %>%
    censoring(blq = DV < LLOQ, lloq = LLOQ) %>%
    binning(bin = TIME) %>%
    vpcstats()
  expect_equal(res$stats$md, c(NA, 4.25, 6.7))
  # Observed (-Inf, 4, 6, 8): q0.5 = 5, q0.95 = 6 + 0.85 * 2 = 7.7.
  expect_equal(res$stats$y, c(NA, 5, 7.7))
})
