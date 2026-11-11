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

test_that("binning() rejects arguments the chosen method cannot take", {
  obs <- as.data.table(pmxvpc::obs_data)[MDV == 0]
  sim <- as.data.table(pmxvpc::sim_data)[MDV == 0]
  o <- simulated(observed(obs, x = TIME, yobs = DV), sim, ysim = DV)
  expect_error(binning(o, bin = "ntile", nbins = 4, xbins = "xmean"), "xbins")
  expect_error(binning(o, bin = "ntile", nbins = 4, nbinz = 3), "nbinz")
  expect_error(binning(o, bin = "centers", centers = c(1, 5, 10), centres = 3), "centres")
  expect_error(binning(o, bin = "breaks", breaks = c(1, 5, 10), bogus = 1), "bogus")
  expect_error(binning(o, bin = "eqcut", nbins = 4, bogus = 1), "bogus")
  expect_error(binning(o, bin = "pam", nbins = 4, bogus = 1), "bogus")
  expect_error(binning(o, bin = "kmeans", nbins = 4, bogus = 1), "bogus")
  expect_error(binning(o, bin = "equal", nbins = 4, bogus = 1), "bogus")
  expect_error(binning(o, bin = "jenks", nbins = 4, bogus = 1), "bogus")
  expect_error(binning(o, bin = NTIME, bogus = 1), "bogus")
  # the message says what is accepted
  expect_error(binning(o, bin = "kmeans", nbins = 4, bogus = 1), "iter.max")
})

test_that("binning() still passes legitimate arguments on", {
  obs <- as.data.table(pmxvpc::obs_data)[MDV == 0]
  sim <- as.data.table(pmxvpc::sim_data)[MDV == 0]
  o <- simulated(observed(obs, x = TIME, yobs = DV), sim, ysim = DV)
  expect_error(binning(o, bin = "kmeans", nbins = 4, iter.max = 20), NA)
  expect_error(binning(o, bin = "kmeans", nbins = 4, nstart = 2), NA)
  expect_error(binning(o, bin = "hclust", nbins = 4, method = "ward.D"), NA)
  expect_error(binning(o, bin = "pretty", nbins = 4, min.n = 2), NA)
  expect_error(binning(o, bin = "quantile", nbins = 4, type = 6), NA)
  expect_error(binning(o, bin = "equal", nbins = 4, dataPrecision = 2), NA)
  expect_error(binning(o, bin = "fixed", fixedBreaks = c(0, 2, 5, 10, 25)), NA)
  expect_error(binning(o, bin = "dpih", scalest = "minim"), NA)
  expect_error(binning(o, bin = "eqcut", nbins = 4, quantile.type = 6), NA)
  # a user-supplied binning function takes whatever it declares
  f <- function(x, k) as.integer(cut(x, k))
  expect_error(binning(o, bin = f, k = 3), NA)
})

test_that("classInt binning gives the number of bins asked for", {
  obs <- as.data.table(pmxvpc::obs_data)[MDV == 0]
  sim <- as.data.table(pmxvpc::sim_data)[MDV == 0]
  o <- simulated(observed(obs, x = TIME, yobs = DV), sim, ysim = DV)
  set.seed(1)
  for (m in c("kmeans", "jenks", "quantile", "equal", "fisher")) {
    v <- binning(o, bin = m, nbins = 4)
    expect_equal(nlevels(v$obs$bin), 4L, info = m)
    # the smallest x is in the first bin together with larger values
    first <- v$obs[x == min(x), bin][1]
    expect_gt(v$obs[bin == first, uniqueN(x)], 1L, label = m)
  }
})

test_that("the first bin includes its lower edge", {
  bins <- function(breaks, x) {
    lab <- pmxvpc::cut_at(breaks)(x)
    match(lab, unique(lab))
  }
  # records at the first break are in the first bin [0, 2]
  expect_equal(bins(c(0, 2, 4), c(0, 0, 1, 2, 3, 4)), c(1, 1, 1, 1, 2, 2))
  # a value on an inner break goes to the lower bin
  expect_equal(bins(c(0, 2, 4), c(1, 2, 3)), c(1, 1, 2))
  # values below the first break are a bin of their own, above the last break too
  expect_equal(bins(c(0, 2, 4), c(-1, 0, 3, 5)), c(1, 2, 3, 4))
  # labels: [b1,b2] for the first bin, (b2,b3] after it
  expect_equal(
    as.character(pmxvpc::cut_at(c(0, 2, 4))(c(0, 1, 3))),
    c("[0,2]", "[0,2]", "(2,4]")
  )
  # the levels are in the order of the bins
  expect_equal(
    levels(pmxvpc::cut_at(c(0, 2, 4))(c(5, -1, 1, 3))),
    c("[-1,0)", "[0,2]", "(2,4]", "(4,5]")
  )
})
