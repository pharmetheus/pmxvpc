test_that("binning() accepts nbins as a data.frame keyed by stratum", {
  obs <- as.data.table(pmxvpc::obs_data)[MDV == 0]
  sim <- as.data.table(pmxvpc::sim_data)[MDV == 0]
  o <- observed(obs, x = TIME, yobs = DV)
  o <- simulated(o, sim, ysim = DV)
  o <- stratify(o, ~GENDER)
  nb <- data.frame(GENDER = c("M", "F"), nbins = c(3, 5))
  v <- binning(o, bin = "ntile", nbins = nb)
  bi <- bininfo(vpcstats(v))
  expect_equal(bi[, uniqueN(bin), by = GENDER][order(GENDER)]$V1, c(5L, 3L))
  # an invalid value inside the data.frame is still rejected
  nb$nbins[2] <- 1
  expect_error(binning(o, bin = "ntile", nbins = nb), "whole number of at least 2")
})
