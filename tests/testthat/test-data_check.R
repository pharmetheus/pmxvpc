test_that("obs and sim data length checks", {
  obs_data <- as.data.table(pmxvpc::obs_data)
  sim_data <- as.data.table(pmxvpc::sim_data)

  ## Subest MDV = 0
  obs_data <- obs_data[MDV == 0]
  sim_data <- sim_data[MDV == 0]

  # Assign observed and simulated data to tidyvpc object
  vpc <- observed(obs_data, x = TIME, yobs = DV)

  vpc <- simulated(vpc, sim_data, ysim = DV)

  # Check for column length
  testthat::expect_length(obs_data, length(vpc$data))

  # Check for row length
  testthat::expect_equal(nrow(obs_data), nrow((vpc$data)))

  # A variable that is not one value per row is rejected
  testthat::expect_error(
    observed(obs_data, x = TIME, yobs = DV[-1]),
    "`yobs` has length"
  )
  testthat::expect_error(
    observed(obs_data, x = TIME[-1], yobs = DV),
    "`x` has length"
  )
  # ... and so is simulated data that is not whole replicates of the observed
  testthat::expect_error(
    simulated(observed(obs_data, x = TIME, yobs = DV), sim_data[-1], ysim = DV),
    "not a whole multiple"
  )
})
