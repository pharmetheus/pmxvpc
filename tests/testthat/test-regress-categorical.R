# Regression tests for categorical VPCs (vpcstats(vpc.type = "categorical")).
#
# These tests pin CURRENT output and are NOT checked for correctness. If a later
# fix changes a value, update the snapshot deliberately and say why in the
# commit message.
#
# pmxvpc names the category columns "prop<level>" (tidyvpc used "prob<level>").
# The default-confidence binning cases (unstratified and stratified by country)
# are already compared with stored CSVs in test-binning.R, so these tests cover
# other settings: confidence level, quantile type, binning method, several
# strata, and the non-stats components.

testthat::local_edition(3)

# Bundled data with the first `nrep` simulation replicates kept so that observed
# and simulated rows stay aligned as simulated() expects.
cat_data <- function(nrep = 20) {
  obs <- as.data.table(pmxvpc::obs_cat_data)
  sim <- as.data.table(pmxvpc::sim_cat_data)
  sim <- sim[seq_len(nrep * nrow(obs))]
  list(obs = obs, sim = sim)
}

test_that("current output: categorical binning with non-default conf.level and quantile.type", {
  d <- cat_data()
  vpc <- observed(d$obs, x = agemonths, yobs = zlencat)
  vpc <- simulated(vpc, d$sim, ysim = DV)
  vpc <- binning(vpc, bin = round(agemonths, 0))
  vpc <- vpcstats(vpc, vpc.type = "categorical", conf.level = 0.8, quantile.type = 6)

  expect_identical(vpc$vpc.type, "categorical")
  expect_snapshot_value(
    as.data.frame(vpc$stats),
    style = "json2",
    tolerance = 1e-6
  )
})

test_that("current output: categorical binning with ntile bins", {
  d <- cat_data()
  vpc <- observed(d$obs, x = agemonths, yobs = zlencat)
  vpc <- simulated(vpc, d$sim, ysim = DV)
  vpc <- binning(vpc, bin = "ntile", nbins = 6)
  vpc <- vpcstats(vpc, vpc.type = "categorical")

  expect_snapshot_value(
    as.data.frame(vpc$stats),
    style = "json2",
    tolerance = 1e-6
  )
  expect_snapshot_value(
    as.data.frame(vpc$xbin),
    style = "json2",
    tolerance = 1e-6
  )
})

test_that("current output: categorical stratified binning, two strata and a subset of replicates", {
  d <- cat_data(nrep = 10)
  d$obs[, AGEGRP := ifelse(agemonths < 12, "young", "old")]
  vpc <- observed(d$obs, x = agemonths, yobs = zlencat)
  vpc <- simulated(vpc, d$sim, ysim = DV)
  vpc <- stratify(vpc, ~ Country_ID_code + AGEGRP)
  vpc <- binning(vpc, bin = "ntile", nbins = 3)
  vpc <- suppressWarnings(vpcstats(vpc, vpc.type = "categorical", conf.level = 0.95))

  expect_snapshot_value(
    as.data.frame(vpc$stats),
    style = "json2",
    tolerance = 1e-6
  )
  expect_snapshot_value(
    unique(as.data.frame(lapply(vpc$strat, as.character))),
    style = "json2",
    tolerance = 1e-6
  )
})

test_that("current output: categorical stats column and level naming", {
  d <- cat_data(nrep = 5)
  vpc <- observed(d$obs, x = agemonths, yobs = zlencat)
  vpc <- simulated(vpc, d$sim, ysim = DV)
  vpc <- binning(vpc, bin = round(agemonths, 0))
  vpc <- vpcstats(vpc, vpc.type = "categorical")

  expect_snapshot_value(
    list(
      names = names(vpc$stats),
      pname = levels(vpc$stats$pname),
      conf.level = vpc$conf.level
    ),
    style = "json2"
  )
})
