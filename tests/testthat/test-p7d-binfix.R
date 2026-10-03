mk_binfix <- function() {
  obs <- as.data.table(pmxvpc::obs_data)[MDV == 0]
  sim <- as.data.table(pmxvpc::sim_data)[MDV == 0]
  simulated(observed(obs, x = TIME, yobs = DV), sim, ysim = DV)
}

test_that("bininfo() orders bins on a variable by the bin value", {
  bi <- bininfo(binning(mk_binfix(), bin = NTIME))
  expect_equal(
    as.numeric(as.character(bi$bin)),
    c(0.25, 0.5, 1, 1.5, 2, 2.5, 3, 4, 6, 8, 12)
  )
})

test_that("bininfo() gives usable xleft/xright for bins that overlap in x", {
  bi <- bininfo(binning(mk_binfix(), bin = NTIME))
  n <- nrow(bi)
  # the bins overlap in TIME (the premise of the test)
  expect_true(any(bi$xmax[-n] > bi$xmin[-1]))
  # xleft < xright, the bins follow each other without gaps or overlaps
  expect_true(all(bi$xleft <= bi$xright))
  expect_equal(bi$xleft[-1], bi$xright[-n])
  # from the smallest to the largest x
  expect_equal(bi$xleft[1], min(bi$xmin))
  expect_equal(bi$xright[n], max(bi$xmax))
  # the boundaries lie between the x positions of the bins (the medians)
  expect_equal(bi$xright[-n], 0.5 * (bi$xmedian[-n] + bi$xmedian[-1]))
  expect_true(all(bi$xcenter >= bi$xleft & bi$xcenter <= bi$xright))
})

test_that("bininfo() keeps the boundaries of bins that do not overlap", {
  bi <- bininfo(binning(mk_binfix(), bin = "eqcut", nbins = 5))
  n <- nrow(bi)
  expect_equal(bi$xright[-n], 0.5 * (bi$xmax[-n] + bi$xmin[-1]))
  expect_equal(bi$xleft[1], bi$xmin[1])
})

test_that("bin = NTIME also gives ordered bins within strata", {
  o <- stratify(mk_binfix(), ~GENDER)
  for (bs in c(TRUE, FALSE)) {
    bi <- bininfo(binning(o, bin = NTIME, by.strata = bs))
    for (g in unique(bi$GENDER)) {
      b <- bi[GENDER == g]
      expect_equal(as.numeric(as.character(b$bin)), sort(as.numeric(as.character(b$bin))))
      expect_true(all(b$xleft <= b$xright), info = bs)
    }
  }
})

test_that("a bin variable that is not numeric orders the bins by median x", {
  o <- mk_binfix()
  # labels that sort differently from x
  f <- function(x) c("late", "mid", "early")[findInterval(x, c(0, 3, 6)) %% 3 + 1]
  bi <- bininfo(binning(o, bin = f))
  expect_false(is.unsorted(bi$xmedian))
})

test_that("binning() warns when nbins is given to a method that ignores it", {
  o <- mk_binfix()
  expect_warning(binning(o, bin = "dpih", nbins = 4), "nbins.*ignored")
  expect_warning(binning(o, bin = "centers", centers = c(1, 5, 10), nbins = 4), "nbins.*ignored")
  expect_warning(binning(o, bin = "breaks", breaks = c(1, 5, 10), nbins = 4), "nbins.*ignored")
  expect_warning(binning(o, bin = "fixed", fixedBreaks = c(0, 5, 25), nbins = 4), "nbins.*ignored")
  # methods that use it, or take it as a hint (pretty, sd), stay quiet
  expect_no_warning(binning(o, bin = "dpih"))
  expect_no_warning(binning(o, bin = "pretty", nbins = 4))
  expect_no_warning(binning(o, bin = "sd", nbins = 4))
  expect_no_warning(binning(o, bin = "ntile", nbins = 4))
})
