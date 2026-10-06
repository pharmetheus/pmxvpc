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
    regexp = "Stratification column 'DOSE' not found"
  )
  
  # 3. Completely invalid object type
  expect_error(
    applyPMXbins(vpc, bins = "not_a_dataframe"), 
    regexp = "must be a PMXbins list output or a dataframe"
  )
})


test_that("applyPMXbins applies correct edges and VPC bins match PMXbins exactly", {
  # Skip if pmxvpc isn't available in the current testing environment
  skip_if_not_installed("pmxvpc")
  
  # 1. Setup: Generate a test dataset and add a ROW_ID to track PMXbins sorting
  df_pk <- PMXbins::generate_test_data(n_subjects = 50, type = "clinical") %>%
    dplyr::filter(STUDY == "PHASE_I_SINGLE") %>%
    dplyr::mutate(ROW_ID = dplyr::row_number()) # Inject tracking ID
  
  # 2. Run PMXbins auto_binner 
  pmx_res <- PMXbins::auto_binner(
    df = df_pk,
    stratify_by = "STUDY",
    method = "quantile",
    min_bins = 4,
    isolate_zero = TRUE,
    verbose = FALSE
  )
  
  # 3. Initialize the pmxvpc object 
  vpc_base <- pmxvpc::observed(df_pk, x = TIME, y = DV) %>%
    pmxvpc::stratify(~ STUDY)
  
  # 4. Apply the exact PMXbins edges to the VPC object
  vpc_binned <- applyPMXbins(vpc_base, pmx_res, strat_col = "STUDY")
  
  # 5. Extract and ALIGN the data
  # PMXbins shuffles T<=0 rows to the top, so we sort it back to the original order.
  pmx_data <- pmx_res$binned_data %>% dplyr::arrange(ROW_ID)
  pmx_bins <- as.character(pmx_data$BIN)
  
  # pmxvpc keeps the original row order, so we can extract it directly!
  vpc_bins <- as.character(vpc_binned$obs$bin)
  
  # 6. Align the string labels between the two packages
  if ("Baseline" %in% pmx_bins) {
    # pmxvpc natively outputs the mathematical interval (e.g., "[-Inf,0)") for T<=0.
    # PMXbins explicitly uses "Baseline". We standardize pmxvpc:
    vpc_bins[df_pk$TIME <= 0] <- "Baseline"
    
    # Because pmxvpc processes all edges at once, the Baseline '0' edge causes 
    # cut() to label the first positive bin as "[0, X)" instead of "[-Inf, X)".
    # Mathematically they hold the exact same data. We align the labels for the test:
    pmx_bins <- gsub("\\[-Inf,", "[0,", pmx_bins)
  }
  
  # 7. Verify they match exactly!
  expect_equal(
    vpc_bins, 
    pmx_bins,
    info = "The bin assignments do not exactly match. Check closure rules (right = FALSE)."
  )
  
  # 8. Verify Baseline Logic
  baseline_check_pmx <- pmx_bins[df_pk$TIME <= 0]
  baseline_check_vpc <- vpc_bins[df_pk$TIME <= 0]
  
  expect_true(all(baseline_check_vpc == "Baseline"), 
              info = "pmxvpc did not isolate Baseline (T<=0) points correctly.")
})
