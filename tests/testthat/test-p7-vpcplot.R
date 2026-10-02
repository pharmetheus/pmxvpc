p7_base <- function() {
  obs <- as.data.table(pmxvpc::obs_data)[MDV == 0]
  sim <- as.data.table(pmxvpc::sim_data)[MDV == 0]
  list(
    obs = obs, sim = sim,
    o = simulated(observed(obs, x = TIME, yobs = DV), sim, ysim = DV)
  )
}
draw <- function(g) {
  pdf(NULL)
  on.exit(dev.off())
  suppressWarnings(print(g))
  invisible(TRUE)
}

test_that("vpcplot(show.points, PI.identify.outlier) works when no percentile is an outlier", {
  b <- p7_base()
  # observed data = one of the simulated replicates, wide interval: no outliers
  o2 <- copy(b$obs)
  o2$DV <- b$sim[REP == 1, DV]
  v <- observed(o2, x = TIME, yobs = DV)
  v <- simulated(v, b$sim[REP > 1], ysim = DV)
  v <- vpcstats(binning(v, bin = NTIME), conf.level = 0.99)
  expect_equal(v$stats[, sum(y < lo | y > hi, na.rm = TRUE)], 0)
  expect_error(g <- vpcplot(v, show.points = TRUE, PI.identify.outlier = TRUE), NA)
  expect_error(draw(g), NA)
  # and with outliers present, both entries are still there
  v1 <- vpcstats(binning(b$o, bin = NTIME))
  expect_gt(v1$stats[, sum(y < lo | y > hi, na.rm = TRUE)], 0)
  expect_error(draw(vpcplot(v1, show.points = TRUE, PI.identify.outlier = TRUE)), NA)
})

test_that("vpcplot(show.points, PI.identify.outlier) works with a single bin and only.median", {
  b <- p7_base()
  v <- vpcstats(binning(b$o, bin = "centers", centers = 5))
  expect_error(draw(vpcplot(v, show.points = TRUE, PI.identify.outlier = TRUE)), NA)
  v <- vpcstats(binning(b$o, bin = NTIME))
  expect_error(
    draw(vpcplot(v, show.points = TRUE, PI.identify.outlier = TRUE, only.median = TRUE)),
    NA
  )
})
