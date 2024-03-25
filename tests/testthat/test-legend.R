
test_that("any combination of only.median, only.outer.pcnl produces the correct legend", {
  obs_data <- pmxvpc::obs_data
  sim_data <- pmxvpc::sim_data
  
  ## Subest MDV = 0
  obs_data <- obs_data[MDV == 0]
  sim_data <- sim_data[MDV == 0]
  
  vpc <- observed(obs_data, x = TIME, y = DV )
  vpc <- simulated(vpc, sim_data, y = DV)
  vpc <- stratify(vpc, ~ GENDER + STUDY)
  vpc <- binless(vpc)
  vpc <-  suppressWarnings(vpcstats(vpc))
  
  p1 <- vpcplot(vpc)
  p2 <- vpcplot(vpc, only.median = TRUE)
  p3 <- vpcplot(vpc, only.outer.pcnl = TRUE)
  
  percLabs1 <- p1$scales$scales[[3]]$get_labels()
  percLabs2 <- p2$scales$scales[[3]]$get_labels()
  percLabs3 <- p3$scales$scales[[3]]$get_labels()
  #Check for equality, dispatches to data.table::all.equal method
  testthat::expect_identical(percLabs1, c("5%", "50%", "95%"))
  testthat::expect_identical(percLabs2, "50%")
  testthat::expect_identical(percLabs3, c("5%", "95%"))
  
})

