p7_obj <- function() {
  obs <- as.data.table(pmxvpc::obs_data)[MDV == 0]
  sim <- as.data.table(pmxvpc::sim_data)[MDV == 0]
  obs$PRED <- sim[REP == 1, PRED]
  list(obs = obs, sim = sim, o = simulated(observed(obs, x = TIME, yobs = DV, pred = PRED), sim, ysim = DV))
}

test_that("vpcstats() and vpcplot() say what is missing", {
  b <- p7_obj()$o
  expect_error(vpcstats(b), "Need to specify binning")
  expect_error(vpcstats(stratify(b, ~GENDER)), "Need to specify binning")
  expect_error(vpcplot(b), "vpcstats\\(\\)")
  expect_error(vpcplot(binning(b, bin = NTIME)), "vpcstats\\(\\)")
})

test_that("binning() and observed() say which argument is missing", {
  p <- p7_obj()
  expect_error(binning(p$o), "`bin` must be specified")
  expect_error(observed(p$obs, x = TIME), "`yobs` must be specified")
  expect_error(observed(p$obs, yobs = DV), "`x` must be specified")
  # x = NULL is still allowed
  expect_error(observed(p$obs, x = NULL, yobs = DV), NA)
})

test_that("binless() validates lambda, optimization.interval and span", {
  p <- p7_obj()
  expect_error(binless(p$o, lambda = c(NA, 5, 3), optimize = FALSE), "lambda")
  expect_error(binless(p$o, lambda = c("a", "b", "c"), optimize = FALSE), "lambda")
  expect_error(binless(p$o, optimization.interval = c(5, 1)), "optimization.interval")
  expect_error(binless(p$o, optimization.interval = c(1, NA)), "optimization.interval")
  expect_error(binless(p$o, optimization.interval = 3), "optimization.interval")
  pc <- predcorrect(p$o, pred = PRED)
  expect_error(binless(pc, lambda = c(3, 5, 3), optimize = FALSE, span = 2), "span")
  expect_error(binless(pc, lambda = c(3, 5, 3), optimize = FALSE, span = 0), "span")
  expect_error(binless(pc, lambda = c(3, 5, 3), optimize = FALSE, span = NA_real_), "span")
  # valid values are accepted
  expect_error(binless(pc, lambda = c(3, 5, 3), optimize = FALSE, span = 0.5), NA)
  expect_error(binless(p$o, lambda = data.table(GENDER_M = c(3, 5, 2)), optimize = FALSE), NA)
})

test_that("vpcplot() checks the length of color.sim.stat and lty.obs.stat", {
  b <- p7_obj()$o
  v <- vpcstats(binning(b, bin = NTIME))
  expect_error(vpcplot(v, color.sim.stat = "red"), "color.sim.stat")
  expect_error(vpcplot(v, lty.obs.stat = "solid"), "lty.obs.stat")
  # one value per percentile: 3, or 1 with only.median, 2 with only.outer.pcnl
  expect_error(vpcplot(v, color.sim.stat = "red", lty.obs.stat = "solid", only.median = TRUE), NA)
  expect_error(vpcplot(v, color.sim.stat = c("red", "blue"), only.median = FALSE, only.outer.pcnl = TRUE), NA)
  expect_error(vpcplot(v, color.sim.stat = c("red", "blue", "green")), NA)
})
