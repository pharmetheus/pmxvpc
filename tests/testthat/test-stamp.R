# vpcplot(add.stamp = TRUE) draws the stamp with PhRame, which is in Suggests.

stamp_vpc <- function() {
  obs <- as.data.table(pmxvpc::obs_data)[MDV == 0]
  sim <- as.data.table(pmxvpc::sim_data)[MDV == 0]
  observed(obs, x = TIME, yobs = DV) %>%
    simulated(sim, ysim = DV) %>%
    binning(bin = NTIME) %>%
    vpcstats()
}

test_that("vpcplot(add.stamp = TRUE) names PhRame when PhRame is not installed", {
  skip_if_not(utils::packageVersion("testthat") >= "3.1.7")
  local_mocked_bindings(.phrame_installed = function() FALSE)
  expect_error(vpcplot(stamp_vpc(), add.stamp = TRUE), "PhRame")
  # Without the stamp, PhRame is not needed.
  expect_s3_class(vpcplot(stamp_vpc()), "ggplot")
})

test_that("vpcplot(add.stamp = TRUE) adds the stamp when PhRame is installed", {
  skip_if_not_installed("PhRame")
  expect_s3_class(vpcplot(stamp_vpc(), add.stamp = TRUE), "ggplot")
})
