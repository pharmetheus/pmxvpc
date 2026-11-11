
test_that("only.median and only.outer.pcnl each set the legend, and together they are an error", {
  obs_data <- pmxvpc::obs_data
  sim_data <- pmxvpc::sim_data

  ## Subest MDV = 0
  obs_data <- obs_data[MDV == 0]
  sim_data <- sim_data[MDV == 0]

  vpc <- observed(obs_data, x = TIME, yobs = DV)
  vpc <- simulated(vpc, sim_data, ysim = DV)
  vpc <- stratify(vpc, ~ GENDER + STUDY)
  vpc <- binless(vpc)
  vpc <- suppressWarnings(vpcstats(vpc))

  p1 <- vpcplot(vpc)
  p2 <- vpcplot(vpc, only.median = TRUE)
  p3 <- vpcplot(vpc, only.outer.pcnl = TRUE)

  # Find the percentile scales by aesthetic rather than by position in the
  # scale list, whose order differs between ggplot2 versions. The fill, colour
  # and linetype scales all carry the percentile labels.
  legend_labels <- function(p, aesth) {
    sc <- ggplot2::ggplot_build(p)$plot$scales$get_scales(aesth)
    sc$get_labels()
  }

  percLabs1 <- legend_labels(p1, "colour")
  percLabs2 <- legend_labels(p2, "colour")
  percLabs3 <- legend_labels(p3, "colour")
  # Check for equality, dispatches to data.table::all.equal method
  testthat::expect_identical(percLabs1, c("5%", "50%", "95%"))
  testthat::expect_identical(percLabs2, "50%")
  testthat::expect_identical(percLabs3, c("5%", "95%"))

  # the fourth combination
  expect_error(
    vpcplot(vpc, only.median = TRUE, only.outer.pcnl = TRUE),
    "can not be TRUE"
  )

  for (aesth in c("fill", "linetype")) {
    testthat::expect_identical(legend_labels(p1, aesth), c("5%", "50%", "95%"))
    testthat::expect_identical(legend_labels(p2, aesth), "50%")
    testthat::expect_identical(legend_labels(p3, aesth), c("5%", "95%"))
  }
})
