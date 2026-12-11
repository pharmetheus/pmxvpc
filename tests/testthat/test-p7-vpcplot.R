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

# (Names with operators or commas, such as ~I(DOSE > 100) or ~cut(TIME, c(0, 2)),
# are a vpcstats() limitation, not a plotting one: data.table reads them as join
# operators in `on =` and `by =`.)
test_that("binned plots draw for every kind of stratification formula", {
  b <- p7_base()
  forms <- c(
    ". ~ GENDER", "GENDER ~ .", "GENDER ~ STUDY", "~GENDER*STUDY",
    "~GENDER:STUDY", "~factor(DOSE)"
  )
  for (f in forms) {
    v <- stratify(b$o, as.formula(f))
    v <- vpcstats(binning(v, bin = NTIME))
    expect_error(draw(vpcplot(v)), NA, label = paste("plot", f))
    expect_error(draw(vpcplot(v, facet = TRUE)), NA, label = paste("facet", f))
  }
})

test_that("a stratification formula A ~ B keeps A in the rows and B in the columns", {
  b <- p7_base()
  fv <- function(f) {
    v <- stratify(b$o, as.formula(f))
    v <- vpcstats(binning(v, bin = NTIME))
    g <- vpcplot(v)
    list(rows = names(g$facet$params$rows), cols = names(g$facet$params$cols))
  }
  expect_equal(fv("GENDER ~ STUDY"), list(rows = "GENDER", cols = "STUDY"))
  expect_equal(fv(". ~ GENDER"), list(rows = character(), cols = "GENDER"))
  expect_equal(fv("GENDER ~ ."), list(rows = "GENDER", cols = character()))
  expect_equal(fv("~GENDER + STUDY"), list(rows = character(), cols = c("GENDER", "STUDY")))
})

test_that("a non-syntactic stratification name works in categorical plots", {
  co <- copy(as.data.table(pmxvpc::obs_cat_data))
  cs <- copy(as.data.table(pmxvpc::sim_cat_data))
  setnames(co, "Country_ID_code", "Country ID")
  v <- observed(co, x = agemonths, yobs = zlencat)
  v <- simulated(v, cs, ysim = DV)
  v <- stratify(v, ~`Country ID`)
  v <- vpcstats(binning(v, bin = "ntile", nbins = 6), vpc.type = "categorical")
  expect_error(draw(vpcplot(v)), NA)
  expect_error(draw(vpcplot(v, facet = TRUE)), NA)
})

test_that("vpcplot() draws a censored binned VPC without ggplot2 warnings", {
  b <- p7_base()
  v <- vpcstats(binning(censoring(b$o, blq = DV < 50, lloq = 50), bin = NTIME))
  expect_true(anyNA(v$stats$y)) # the PsN blanking leaves NA rows
  pdf(NULL)
  on.exit(dev.off())
  expect_no_warning(print(vpcplot(v)))
  expect_no_warning(print(vpcplot(v, smooth = TRUE)))
  expect_no_warning(print(vpcplot(v, PI.identify.outlier = TRUE, show.points = TRUE)))
  expect_no_warning(print(vpcplot(v, only.median = TRUE)))
})

test_that("vpcplot() draws the outer percentile areas in a darker grey than the panel of theme_grey()", {
  b <- p7_base()
  v <- vpcstats(binning(b$o, bin = NTIME))
  fills <- function(g) {
    d <- ggplot2::ggplot_build(g)$data
    d <- Filter(function(x) "fill" %in% names(x), d)
    unique(do.call(rbind, lapply(d, function(x) x[, c("group", "fill", "alpha")])))
  }
  f <- fills(vpcplot(v))
  # group 1 and 3 are the outer percentiles, group 2 the median
  expect_equal(f$fill[f$group %in% c(1, 3)], rep("grey55", 2))
  expect_equal(f$fill[f$group == 2], "#F4ADAD")
  # visibly darker than the panel of theme_grey() (grey92) and than the median area
  lum <- function(x) mean(grDevices::col2rgb(x))
  expect_lt(lum("grey55"), lum("grey92") - 60)
  expect_lt(lum("grey55"), lum("#F4ADAD"))
  # a user-supplied colour still wins
  f2 <- fills(vpcplot(v, color.sim.stat = c("blue", "red", "blue")))
  expect_equal(f2$fill[f2$group %in% c(1, 3)], c("blue", "blue"))
})
