# Checks of the inputs of binless() and vpcstats().

test_that("vpcstats() checks qpred", {
  d <- sim_small(nid = 40, nrep = 30)
  b <- g_base(d$od, d$sd)
  for (v in list(binless(b, optimize = FALSE, lambda = g_L), binning(b, bin = TIME))) {
    expect_error(vpcstats(v, qpred = c(0, 0.5, 1)), "qpred.*between 0 and 1")
    expect_error(vpcstats(v, qpred = c(0.5, 0.5, 0.9)), "qpred.*distinct")
    expect_error(vpcstats(v, qpred = c(0.1, NA, 0.9)), "qpred")
    expect_error(vpcstats(v, qpred = c("a", "b", "c")), "qpred")
    expect_error(vpcstats(v, qpred = c(0.1, 0.9)), "qpred")
  }
})

test_that("vpcstats() checks conf.level", {
  d <- sim_small(nid = 40, nrep = 30)
  b <- g_base(d$od, d$sd)
  for (v in list(binless(b, optimize = FALSE, lambda = g_L), binning(b, bin = TIME))) {
    for (cl in list(1.5, 0, 1, -0.2, NA_real_, c(0.5, 0.9), "0.9")) {
      expect_error(vpcstats(v, conf.level = cl), "conf.level", label = format(cl))
    }
  }
})

test_that("binless() checks optimization.interval and lambda are finite", {
  d <- sim_small(nid = 40, nrep = 30)
  b <- g_base(d$od, d$sd)
  expect_error(binless(b, optimization.interval = c(0, Inf)), "optimization.interval")
  expect_error(binless(b, optimization.interval = c(-Inf, 3)), "optimization.interval")
  expect_error(binless(b, optimization.interval = c(5, 1)), "optimization.interval")
  expect_error(binless(b, optimize = FALSE, lambda = c(2, Inf, 2)), "lambda.*finite")
  expect_error(
    binless(b, optimize = FALSE, lambda = data.frame(a = c(1, 2, -Inf))),
    "lambda.*finite"
  )
})

test_that("binless() needs finite DV and x", {
  d <- sim_small(nid = 40, nrep = 30)
  od <- copy(d$od)[3, DV := Inf]
  expect_error(
    g_base(od, d$sd) %>% binless(optimize = FALSE, lambda = g_L) %>% vpcstats(),
    "Inf"
  )
  od <- copy(d$od)[3, TIME := Inf]
  sd <- copy(d$sd)[, TIME := rep(od$TIME, 30)]
  expect_error(
    g_base(od, sd) %>% binless(optimize = FALSE, lambda = g_L) %>% vpcstats(),
    "Inf"
  )
})

test_that("a constant observed DV in a stratum is a clear error when optimizing", {
  d <- sim_small(nid = 40, nrep = 30)
  od <- copy(d$od)[, DV := 5]
  expect_warning(
    expect_error(g_base(od, d$sd) %>% binless() %>% vpcstats(), "constant"),
    NA
  )
  od <- copy(d$od)[GRP == "B", DV := 5]
  expect_error(
    g_base(od, d$sd) %>% stratify(~GRP) %>% binless() %>% vpcstats(),
    "constant.*stratum B"
  )
})
