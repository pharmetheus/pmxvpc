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

  location <- test_path("ref", "Binning", "cat_stats.csv")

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

  location <- test_path("ref", "Binning", "cat_strat_stats.csv")

  stats <- fread(location, colClasses = c(pname = "factor"))
  stats$bin <- as.factor(stats$bin)

  setkeyv(stats, c(names(vpc$strat), "xbin"))


  # Check for equality, dispatches to data.table::all.equal method
  testthat::expect_identical(all.equal(vpc$stats, stats), TRUE)
})

# Helper: which rows share a bin, independent of the label text
partition <- function(bin) {
  match(as.character(bin), unique(as.character(bin)))
}

# Observed data with baseline records (TIME 0), as PMXbins takes them
pmxbins_obs <- function() {
  obs <- as.data.frame(obs_data[obs_data$MDV == 0, c("ID", "TIME", "DV", "STUDY")])
  obs$ROW <- seq_len(nrow(obs))
  obs
}

test_that("applyPMXbins puts the same rows in a bin as PMXbins (unstratified)", {
  skip_if_not_installed("PMXbins")
  obs <- pmxbins_obs()
  res <- PMXbins::auto_binner(obs, verbose = FALSE)
  # Rows exactly on the inner edges, which belong to the bin below
  edges <- sort(unique(c(res$bin_edges$bin_lower, res$bin_edges$bin_upper)))
  on_edge <- edges[is.finite(edges) & edges > 0]
  extra <- obs[seq_along(on_edge), ]
  extra$TIME <- on_edge
  obs <- rbind(obs, extra)

  expected <- PMXbins::apply_bins(obs, res)$BIN
  vpc <- observed(obs, x = TIME, yobs = DV) %>% applyPMXbins(res)

  expect_equal(partition(vpc$obs$bin), partition(expected))
})

test_that("applyPMXbins puts the same rows in a bin as PMXbins (stratified)", {
  skip_if_not_installed("PMXbins")
  obs <- pmxbins_obs()
  res <- PMXbins::auto_binner(obs, stratify_by = "STUDY", verbose = FALSE)
  e <- res$bin_edges
  on_edge <- e[is.finite(e$bin_upper) & e$bin_upper > 0, ]
  extra <- obs[seq_len(nrow(on_edge)), ]
  extra$TIME <- on_edge$bin_upper
  extra$STUDY <- on_edge$STUDY
  obs <- rbind(obs, extra)

  expected <- PMXbins::apply_bins(obs, res)$BIN
  vpc <- observed(obs, x = TIME, yobs = DV) %>%
    stratify(~STUDY) %>%
    applyPMXbins(res)

  # Same rows together within each stratum
  for (st in unique(obs$STUDY)) {
    i <- obs$STUDY == st
    expect_equal(partition(vpc$obs$bin[i]), partition(expected[i]), info = st)
  }
  # The strata have different edges, so a pooled set of edges would differ
  expect_false(identical(
    e$bin_upper[e$STUDY == "Study A"][1:2], e$bin_upper[e$STUDY == "Study B"][1:2]
  ))
})

test_that("applyPMXbins assigns a value on an edge to the lower bin", {
  # (0, 4], (4, 8]; the lowest edge belongs to the first bin
  bins <- data.frame(bin_lower = c(0, 4), bin_upper = c(4, 8), bin_closed = c("both", "right"))
  obs <- data.frame(ID = 1:6, TIME = c(0, 2, 4, 4.01, 8, 7), DV = 1:6)
  vpc <- observed(obs, x = TIME, yobs = DV) %>% applyPMXbins(bins)
  expect_equal(partition(vpc$obs$bin), c(1, 1, 1, 2, 2, 2))
})

test_that("applyPMXbins stops when the bins are not right-closed", {
  obs <- data.frame(ID = 1:3, TIME = c(1, 5, 9), DV = 1:3)
  vpc <- observed(obs, x = TIME, yobs = DV)
  for (closed in c("left", "mixed")) {
    bins <- data.frame(bin_lower = c(0, 4), bin_upper = c(4, 8), bin_closed = closed)
    expect_error(applyPMXbins(vpc, bins), "bin_closed")
    expect_error(applyPMXbins(vpc, list(bin_edges = bins)), "bin_closed")
  }
  ok <- data.frame(bin_lower = c(0, 4), bin_upper = c(4, 8), bin_closed = c("both", "right"))
  expect_no_error(applyPMXbins(vpc, ok))
})

test_that("applyPMXbins catches bad inputs and missing columns", {
  vpc <- observed(data.frame(TIME = 1, DV = 1), x = TIME, yobs = DV)

  bad_df_1 <- data.frame(wrong_column = 1:5)
  expect_error(
    applyPMXbins(vpc, bins = bad_df_1),
    "Columns 'bin_lower' and 'bin_upper' not found",
    fixed = TRUE
  )
  expect_error(
    applyPMXbins(vpc, bins = list(summary_stats = bad_df_1)),
    "Columns 'bin_lower' and 'bin_upper' not found",
    fixed = TRUE
  )

  bad_df_2 <- data.frame(bin_lower = 1:5, bin_upper = 2:6, OTHER_COL = "A")
  expect_error(
    applyPMXbins(vpc, bins = bad_df_2, strat_col = "DOSE"),
    "Stratification column(s) 'DOSE' not found in the bin data.",
    fixed = TRUE
  )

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
