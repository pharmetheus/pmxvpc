test_that("obs bins equal stats bins", {
  obs_data <- as.data.table(pmxvpc::obs_data)
  sim_data <- as.data.table(pmxvpc::sim_data)

  ## Subest MDV = 0
  obs_data <- obs_data[MDV == 0]
  sim_data <- sim_data[MDV == 0]

  unique_bins_obs <- as.factor(unique(obs_data$NTIME))
  # Assign observed and simulated data to tidyvpc object
  vpc <- observed(obs_data, x = TIME, yobs = DV)

  vpc <- simulated(vpc, sim_data, ysim = DV)

  vpc <- binning(vpc, bin = NTIME)

  vpc <- vpcstats(vpc)

  unique_bins_vpc <- unique(vpc$stats$bin)

  # Check that bins match for binning on xvar NTIME
  testthat::expect_equal(unique_bins_obs, unique_bins_vpc)
})


test_that("cat obs vpcstats is correct", {
  obs_cat_data <- as.data.table(pmxvpc::obs_cat_data)
  sim_cat_data <- as.data.table(pmxvpc::sim_cat_data)

  vpc <- observed(obs_cat_data, x = agemonths, yobs = zlencat)
  vpc <- simulated(vpc, sim_cat_data, ysim = DV)
  vpc <- binning(vpc, bin = round(agemonths, 0))
  vpc <- vpcstats(vpc, vpc.type = "categorical")

  location <- system.file("extdata/Binning", "cat_stats.csv", package = "pmxvpc")

  stats <- fread(location, colClasses = c(pname = "factor"))
  stats$bin <- as.factor(stats$bin)

  setkeyv(stats, c("xbin"))


  # Check for equality, dispatches to data.table::all.equal method
  testthat::expect_identical(all.equal(vpc$stats, stats), TRUE)
})



test_that("cat obs strat vpcstats is correct", {
  obs_cat_data <- as.data.table(pmxvpc::obs_cat_data)
  sim_cat_data <- as.data.table(pmxvpc::sim_cat_data)

  vpc <- observed(obs_cat_data, x = agemonths, yobs = zlencat)
  vpc <- simulated(vpc, sim_cat_data, ysim = DV)
  vpc <- stratify(vpc, ~Country_ID_code)
  vpc <- binning(vpc, bin = round(agemonths, 0))
  vpc <- vpcstats(vpc, vpc.type = "categorical")

  location <- system.file("extdata/Binning", "cat_strat_stats.csv", package = "pmxvpc")

  stats <- fread(location, colClasses = c(pname = "factor"))
  stats$bin <- as.factor(stats$bin)

  setkeyv(stats, c(names(vpc$strat), "xbin"))


  # Check for equality, dispatches to data.table::all.equal method
  testthat::expect_identical(all.equal(vpc$stats, stats), TRUE)
})

# Helper: bin centre assigned to each observation, as numeric
obs_bin_centers <- function(vpc) {
  as.numeric(as.character(vpc$obs$bin))
}

test_that("applyPMXbins assigns each observation to the nearest midpoint (unstratified)", {
  set.seed(1)
  # Times chosen to sit inside, on the edge of, and beyond the bin range.
  # Exact ties (4, 9, 18) go to the lower centre (which.min takes the first).
  obs_time <- c(0.5, 1.9, 3.9, 4, 4.1, 8, 9, 9.1, 15, 18, 18.1, 23, 30)
  expected <- c(2, 2, 2, 2, 6, 6, 6, 12, 12, 12, 24, 24, 24)
  n <- length(obs_time)
  obs_df <- data.frame(ID = seq_len(n), TIME = obs_time, DV = runif(n, 10, 100))
  sim_df <- data.frame(
    ID = rep(seq_len(n), 5),
    TIME = rep(obs_time, 5),
    DV = runif(5 * n, 10, 100)
  )

  vpc <- observed(obs_df, x = TIME, yobs = DV) %>%
    simulated(sim_df, ysim = DV)

  # PMXbins summary_stats as a bare data.frame; unsorted and with repeated
  # midpoints, which must be de-duplicated
  mock_bins <- data.frame(bin_midpoint = c(12, 2, 24, 6, 2))

  vpc_binned <- applyPMXbins(vpc, bins = mock_bins)

  expect_equal(obs_bin_centers(vpc_binned), expected)
  expect_equal(levels(vpc_binned$obs$bin), c("2", "6", "12", "24"))

  vpc_stats <- vpcstats(vpc_binned)
  expect_s3_class(vpc_stats$stats, "data.frame")
  expect_equal(sort(as.numeric(as.character(unique(vpc_stats$stats$bin)))), c(2, 6, 12, 24))
})

test_that("applyPMXbins applies stratum-specific midpoints (stratified)", {
  set.seed(2)
  # Time 8 is nearest to 12 in the 20 mg stratum (centres 2, 12) but nearest
  # to 3 in the 40 mg stratum (centres 3, 14)
  obs_df <- data.frame(
    ID = 1:8,
    TIME = c(1, 8, 13, 20, 1, 8, 13, 20),
    DV = runif(8, 10, 100),
    DOSE = rep(c("20 mg", "40 mg"), each = 4)
  )
  expected <- c(2, 12, 12, 12, 3, 3, 14, 14)
  sim_df <- data.frame(
    ID = rep(obs_df$ID, 5),
    TIME = rep(obs_df$TIME, 5),
    DV = runif(40, 10, 100),
    DOSE = rep(obs_df$DOSE, 5)
  )

  vpc <- observed(obs_df, x = TIME, yobs = DV) %>%
    simulated(sim_df, ysim = DV) %>%
    stratify(~DOSE)

  # Full PMXbins list structure, several rows per stratum
  mock_pmx_list <- list(
    summary_stats = data.frame(
      DOSE = c("20 mg", "20 mg", "40 mg", "40 mg"),
      bin_midpoint = c(2, 12, 3, 14)
    )
  )

  vpc_binned <- applyPMXbins(vpc, bins = mock_pmx_list, strat_col = "DOSE")

  expect_equal(obs_bin_centers(vpc_binned), expected)
  expect_equal(
    sort(as.numeric(as.character(unique(vpc_binned$obs$bin[obs_df$DOSE == "20 mg"])))),
    c(2, 12)
  )
  expect_equal(
    sort(as.numeric(as.character(unique(vpc_binned$obs$bin[obs_df$DOSE == "40 mg"])))),
    c(3, 14)
  )

  vpc_stats <- vpcstats(vpc_binned)
  expect_setequal(unique(vpc_stats$stats$DOSE), c("20 mg", "40 mg"))
  stats_20 <- as.numeric(as.character(unique(vpc_stats$stats$bin[vpc_stats$stats$DOSE == "20 mg"])))
  stats_40 <- as.numeric(as.character(unique(vpc_stats$stats$bin[vpc_stats$stats$DOSE == "40 mg"])))
  expect_setequal(stats_20, c(2, 12))
  expect_setequal(stats_40, c(3, 14))
})

test_that("applyPMXbins catches bad inputs and missing columns", {
  vpc <- observed(data.frame(TIME = 1, DV = 1), x = TIME, yobs = DV)

  # 1. Missing bin_midpoint column
  bad_df_1 <- data.frame(wrong_column = 1:5)
  expect_error(
    applyPMXbins(vpc, bins = bad_df_1),
    "Column 'bin_midpoint' not found in the bin data.",
    fixed = TRUE
  )
  # Same check when the data frame comes wrapped in a PMXbins list
  expect_error(
    applyPMXbins(vpc, bins = list(summary_stats = bad_df_1)),
    "Column 'bin_midpoint' not found in the bin data.",
    fixed = TRUE
  )

  # 2. Missing stratification column
  bad_df_2 <- data.frame(bin_midpoint = 1:5, OTHER_COL = "A")
  expect_error(
    applyPMXbins(vpc, bins = bad_df_2, strat_col = "DOSE"),
    "Stratification column 'DOSE' not found in the bin data.",
    fixed = TRUE
  )

  # 3. Completely invalid object type, and a list without summary_stats
  expect_error(
    applyPMXbins(vpc, bins = "not_a_dataframe"),
    "The 'bins' argument must be a PMXbins list output or a dataframe.",
    fixed = TRUE
  )
  expect_error(
    applyPMXbins(vpc, bins = list(other = 1)),
    "The 'bins' argument must be a PMXbins list output or a dataframe.",
    fixed = TRUE
  )
})
