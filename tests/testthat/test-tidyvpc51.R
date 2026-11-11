# tidyvpc #51 (fixed there in a5e220f): a classInt method on a stratum whose x
# has a single value failed in classInt ("single unique value"). That stratum
# is one bin.
test_that("classInt binning works on a stratum with a single x value", {
  withr::local_options(pmxvpc.min_replicates_warning = FALSE)
  obs <- data.table::copy(obs_data[MDV == 0])
  sim <- data.table::copy(sim_data[MDV == 0])
  obs[, G := ifelse(ID <= 5, "single", "many")]
  obs[G == "single", TIME := 2]
  nrep <- nrow(sim) / nrow(obs)
  sim[, G := rep(obs$G, nrep)]
  sim[rep(obs$G, nrep) == "single", TIME := 2]
  for (m in c("jenks", "kmeans", "equal", "quantile")) {
    set.seed(1)
    v <- observed(obs, x = TIME, yobs = DV) %>%
      simulated(sim, ysim = DV) %>%
      stratify(~G) %>%
      binning(bin = m, nbins = 3) %>%
      vpcstats()
    bi <- bininfo(v)
    expect_equal(nrow(bi[G == "single"]), 1, label = m)
    expect_equal(bi[G == "single"]$nobs, sum(obs$G == "single"), label = m)
    expect_gt(nrow(bi[G == "many"]), 1, label = m)
  }
})
