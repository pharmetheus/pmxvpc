test_that("obs bins equal stats bins", {
  obs_data <- as.data.table(pmxvpc::obs_data)
  sim_data <- as.data.table(pmxvpc::sim_data)
  
  ## Subest MDV = 0
  obs_data <- obs_data[MDV == 0]
  sim_data <- sim_data[MDV == 0]
  
  unique_bins_obs <- as.factor(unique(obs_data$NTIME))
  #Assign observed and simulated data to tidyvpc object
  vpc <- observed(obs_data, x = TIME, y = DV )
  
  vpc <- simulated(vpc, sim_data, y = DV)
  
  vpc <- binning(vpc, bin = NTIME)
  
  vpc <- vpcstats(vpc)
  
  unique_bins_vpc <- unique(vpc$stats$bin)

  #Check that bins match for binning on xvar NTIME
  testthat::expect_equal(unique_bins_obs, unique_bins_vpc)
  
})


test_that("cat obs vpcstats is correct", {
  obs_cat_data <- as.data.table(pmxvpc::obs_cat_data)
  sim_cat_data <- as.data.table(pmxvpc::sim_cat_data)
  
  vpc <- observed(obs_cat_data, x = agemonths, y = zlencat )
  vpc <- simulated(vpc, sim_cat_data, y = DV)
  vpc <- binning(vpc, bin = round(agemonths, 0))
  vpc <- vpcstats(vpc, vpc.type = "categorical")
  
  location=system.file("extdata/Binning","cat_stats.csv",package="pmxvpc")
  
  stats <- fread(location, colClasses = c(pname = "factor"))
  stats$bin <- as.factor(stats$bin)
  
  setkeyv(stats, c("xbin"))
  
  
  #Check for equality, dispatches to data.table::all.equal method
  testthat::expect_identical(all.equal(vpc$stats, stats), TRUE)

})



test_that("cat obs strat vpcstats is correct", {
  obs_cat_data <- as.data.table(pmxvpc::obs_cat_data)
  sim_cat_data <- as.data.table(pmxvpc::sim_cat_data)
  
  vpc <- observed(obs_cat_data, x = agemonths, y = zlencat )
  vpc <- simulated(vpc, sim_cat_data, y = DV)
  vpc <- stratify(vpc, ~ Country_ID_code)
  vpc <- binning(vpc, bin = round(agemonths, 0))
  vpc <- vpcstats(vpc, vpc.type = "categorical")
  
  location=system.file("extdata/Binning","cat_strat_stats.csv",package="pmxvpc")
  
  stats <- fread(location, colClasses = c(pname = "factor"))
  stats$bin <- as.factor(stats$bin)

  setkeyv(stats, c(names(vpc$strat), "xbin"))
  
  
  #Check for equality, dispatches to data.table::all.equal method
  testthat::expect_identical(all.equal(vpc$stats, stats), TRUE)
  
})

test_that("applyPMXbins works for unstratified VPC", {
  # 1. Setup mock data
  obs_df <- data.frame(ID = 1:20, TIME = runif(20, 0, 24), DV = runif(20, 10, 100))
  sim_df <- data.frame(ID = rep(1:20, each = 5), TIME = rep(obs_df$TIME, each = 5), DV = runif(100, 10, 100))
  
  vpc <- observed(obs_df, x = TIME, y = DV) %>%
    simulated(sim_df, y = DV)
  
  # 2. Mock a PMXbins summary_stats dataframe
  mock_bins <- data.frame(bin_midpoint = c(2, 6, 12, 24))
  
  # 3. Apply bins and calculate stats
  vpc_binned <- applyPMXbins(vpc, bins = mock_bins)
  vpc_stats <- vpcstats(vpc_binned)
  
  # 4. Assertions
  expect_true(!is.null(vpc_stats$stats), info = "vpcstats failed to calculate after unstratified applyPMXbins.")
})

test_that("applyPMXbins works for stratified VPC", {
  # 1. Setup mock stratified data
  obs_df <- data.frame(
    ID = 1:20, 
    TIME = runif(20, 0, 24), 
    DV = runif(20, 10, 100), 
    DOSE = rep(c("20 mg", "40 mg"), 10)
  )
  sim_df <- data.frame(
    ID = rep(1:20, each = 5), 
    TIME = rep(obs_df$TIME, each = 5), 
    DV = runif(100, 10, 100),
    DOSE = rep(obs_df$DOSE, each = 5)
  )
  
  vpc <- observed(obs_df, x = TIME, y = DV) %>%
    simulated(sim_df, y = DV) %>%
    stratify(~DOSE)
  
  # 2. Mock a stratified PMXbins summary_stats dataframe (full list structure)
  mock_pmx_list <- list(
    summary_stats = data.frame(
      DOSE = c("20 mg", "20 mg", "40 mg", "40 mg"),
      bin_midpoint = c(2, 12, 3, 14)
    )
  )
  
  # 3. Apply bins and calculate stats
  vpc_binned <- applyPMXbins(vpc, bins = mock_pmx_list, strat_col = "DOSE")
  vpc_stats <- vpcstats(vpc_binned)
  
  # 4. Assertions
  expect_true(!is.null(vpc_stats$stats), info = "vpcstats failed to calculate after stratified applyPMXbins.")
  expect_true(all(c("20 mg", "40 mg") %in% vpc_stats$stats$DOSE), info = "Stratification was lost during binning.")
})

test_that("applyPMXbins catches bad inputs and missing columns", {
  vpc <- observed(data.frame(TIME = 1, DV = 1), x = TIME, y = DV)
  
  # 1. Missing bin_midpoint column
  bad_df_1 <- data.frame(wrong_column = 1:5)
  expect_error(
    applyPMXbins(vpc, bins = bad_df_1), 
    regexp = "Column 'bin_midpoint' not found"
  )
  
  # 2. Missing stratification column
  bad_df_2 <- data.frame(bin_midpoint = 1:5, OTHER_COL = "A")
  expect_error(
    applyPMXbins(vpc, bins = bad_df_2, strat_col = "DOSE"), 
    regexp = "Stratification column 'DOSE' not found"
  )
  
  # 3. Completely invalid object type
  expect_error(
    applyPMXbins(vpc, bins = "not_a_dataframe"), 
    regexp = "must be a PMXbins list output or a dataframe"
  )
})
