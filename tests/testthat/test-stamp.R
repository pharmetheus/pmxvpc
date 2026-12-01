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
  # The check for PhRame is replaced by hand rather than with
  # local_mocked_bindings(), which needs testthat >= 3.1.7 (CI has 3.1.5).
  installed <- get(".phrame_installed", envir = asNamespace("pmxvpc"))
  utils::assignInNamespace(".phrame_installed", function() FALSE, ns = "pmxvpc")
  withr::defer(
    utils::assignInNamespace(".phrame_installed", installed, ns = "pmxvpc")
  )
  expect_error(
    vpcplot(stamp_vpc(), add.stamp = TRUE),
    "add.stamp = TRUE needs the package PhRame, which is not installed.",
    fixed = TRUE
  )
  # Without the stamp, PhRame is not needed.
  expect_s3_class(vpcplot(stamp_vpc()), "ggplot")
})

test_that("vpcplot(add.stamp = TRUE) adds the stamp when PhRame is installed", {
  skip_if_not_installed("PhRame")
  expect_s3_class(vpcplot(stamp_vpc(), add.stamp = TRUE), "ggplot")
})
