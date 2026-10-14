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
  
  # 2. Mock a PMXbins summary_stats dataframe with exact edge columns
  mock_bins <- data.frame(
    bin_lower = c(0, 8, 16),
    bin_upper = c(8, 16, 25) # Extended to 25 to safely catch runif up to 24
  )
  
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
  
  # 2. Mock a stratified PMXbins summary_stats dataframe with edges
  mock_pmx_list <- list(
    summary_stats = data.frame(
      DOSE = c("20 mg", "20 mg", "40 mg", "40 mg"),
      bin_lower = c(0, 12, 0, 10),
      bin_upper = c(12, 25, 10, 25)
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
  
  # 1. Missing edge columns
  bad_df_1 <- data.frame(wrong_column = 1:5)
  expect_error(
    applyPMXbins(vpc, bins = bad_df_1), 
    regexp = "Columns 'bin_lower' and 'bin_upper' not found"
  )
  
  # 2. Missing stratification column
  bad_df_2 <- data.frame(bin_lower = 1:5, bin_upper = 2:6, OTHER_COL = "A")
  expect_error(
    applyPMXbins(vpc, bins = bad_df_2, strat_col = "DOSE"), 
    regexp = "Stratification column\\(s\\) 'DOSE' not found"
  )
  
  # 3. Completely invalid object type
  expect_error(
    applyPMXbins(vpc, bins = "not_a_dataframe"), 
    regexp = "must be a PMXbins list output or a dataframe"
  )
})


# Same bins in pmxvpc and PMXbins, regardless of labels
same_partition <- function(a, b) {
  a <- as.character(a)
  b <- as.character(b)
  nrow(unique(data.frame(a, b))) == length(unique(a)) &&
    length(unique(a)) == length(unique(b))
}

test_that("applyPMXbins reproduces stratified PMXbins bins without strat_col", {
  skip_if_not_installed("PMXbins")

  df_pk <- PMXbins::generate_test_data(n_subjects = 60, type = "clinical")
  pmx_res <- PMXbins::auto_binner(df_pk, stratify_by = "STUDY", method = "psn",
                                  n_bins = 6, isolate_zero = TRUE)

  vpc <- observed(df_pk, x = TIME, y = DV) %>%
    stratify(~ STUDY) %>%
    applyPMXbins(pmx_res)

  pmx_bins <- PMXbins::apply_bins(df_pk, pmx_res)
  # Pooled edges would split bins of one stratum at another's edges
  expect_true(same_partition(paste(pmx_bins$STUDY, pmx_bins$BIN),
                             paste(vpc$strat$STUDY, vpc$obs$bin)))
})

test_that("applyPMXbins uses right-closed bins and keeps time 0 in Baseline", {
  obs_df <- data.frame(ID = 1:6, TIME = c(0, 0, 1, 2, 3, 4), DV = 1:6)
  vpc <- observed(obs_df, x = TIME, y = DV)
  edges <- data.frame(bin_lower = c(-Inf, 0, 2), bin_upper = c(0, 2, Inf))

  bins <- as.character(applyPMXbins(vpc, edges)$obs$bin)
  expect_equal(length(unique(bins)), 3)
  expect_equal(bins[1], bins[2])        # time 0 is Baseline
  expect_false(bins[3] == bins[1])
  expect_equal(bins[3], bins[4])        # time 2 closes (0, 2]
  expect_false(bins[5] == bins[4])
})

test_that("applyPMXbins stops when stratification differs from the VPC", {
  obs_df <- data.frame(ID = 1:4, TIME = c(1, 2, 3, 4), DV = 1:4, FORM = c("A", "A", "B", "B"))
  edges <- data.frame(FORM = c("A", "A", "B"), bin_lower = c(0, 1.5, 0), bin_upper = c(1.5, Inf, Inf))
  bins <- list(bin_edges = edges, settings = list(stratify_by = "FORM"))

  vpc <- observed(obs_df, x = TIME, y = DV)
  expect_error(applyPMXbins(vpc, bins), regexp = "stratified by FORM but the VPC is not stratified")

  vpc_c <- observed(obs_df, x = TIME, y = DV) %>% stratify(~ FORM)
  expect_error(applyPMXbins(vpc_c, bins[["bin_edges"]][1:2, ], strat_col = "FORM"),
               regexp = "No bin edges for VPC stratum/strata: B")

  binned <- applyPMXbins(vpc_c, bins)
  expect_equal(length(unique(binned$obs$bin[obs_df$FORM == "A"])), 2)
  expect_equal(length(unique(binned$obs$bin[obs_df$FORM == "B"])), 1)
})
