# Regression tests for vpcplot().
#
# These tests pin the CURRENT output of vpcplot() (layer data, facet layout and
# labels of the built ggplot object). They are NOT checked for correctness: a
# recorded value only says what the code did when it was recorded. A later fix
# that changes a value must update the snapshot deliberately and say why in
# the commit message.
testthat::local_edition(3)

n_rep <- 5

# Observed data with a PRED column, as in the package examples.
make_obs <- function() {
  obs_data <- data.table::copy(pmxvpc::obs_data)[MDV == 0]
  sim_data <- data.table::copy(pmxvpc::sim_data)[MDV == 0]
  obs_data$PRED <- sim_data[REP == 1, PRED]
  obs_data
}

# Simulated data restricted to the first few replicates; rows stay aligned
# with the observed data within each replicate.
make_sim <- function() {
  data.table::copy(pmxvpc::sim_data)[MDV == 0 & REP <= n_rep]
}

make_cat <- function() {
  list(
    obs = data.table::copy(pmxvpc::obs_cat_data),
    sim = data.table::copy(pmxvpc::sim_cat_data)[Replicate <= n_rep]
  )
}

# Keep the parts of a built plot that describe what is drawn, and drop
# columns that are pure ggplot2 defaults or that differ between versions.
drop_cols <- c("flipped_aes", "size", "linewidth", "stroke")

built_layers <- function(p) {
  lapply(ggplot2::ggplot_build(p)$data, function(d) {
    d <- as.data.frame(d)
    # Sorted by name: the column order of built layer data differs
    # between ggplot2 versions.
    d[, sort(setdiff(names(d), drop_cols)), drop = FALSE]
  })
}

plot_summary <- function(p) {
  b <- ggplot2::ggplot_build(p)
  layout <- as.data.frame(b$layout$layout)
  layout[] <- lapply(layout, function(v) if (is.factor(v)) as.character(v) else v)
  list(
    layers = built_layers(p),
    geoms = vapply(p$layers, function(l) class(l$geom)[1], character(1)),
    layout = layout,
    xlab = as.character(b$plot$labels$x),
    ylab = as.character(b$plot$labels$y),
    legend = lapply(
      # Not shape: ggplot2 versions differ on whether unused manual
      # labels are listed. The shapes in use are in the layer data.
      c("colour", "fill", "linetype"),
      function(a) {
        sc <- b$plot$scales$get_scales(a)
        if (is.null(sc)) NULL else list(name = sc$name, labels = sc$get_labels())
      }
    )
  )
}

test_that("current output: continuous binning", {
  obs_data <- make_obs()
  sim_data <- make_sim()
  vpc <- observed(obs_data, x = TIME, yobs = DV) |>
    simulated(sim_data, ysim = DV) |>
    binning(bin = NTIME) |>
    vpcstats()
  expect_snapshot_value(
    plot_summary(vpcplot(vpc)),
    style = "json2",
    tolerance = 1e-6
  )
})

test_that("current output: continuous binning with points and boundaries off", {
  obs_data <- make_obs()
  sim_data <- make_sim()
  vpc <- observed(obs_data, x = TIME, yobs = DV) |>
    simulated(sim_data, ysim = DV) |>
    binning(bin = NTIME) |>
    vpcstats()
  expect_snapshot_value(
    plot_summary(vpcplot(vpc, show.points = TRUE, show.boundaries = FALSE, PI.identify.outlier = TRUE)),
    style = "json2",
    tolerance = 1e-6
  )
})

test_that("current output: continuous binless with fixed lambda", {
  obs_data <- make_obs()
  sim_data <- make_sim()
  set.seed(1234)
  vpc <- observed(obs_data, x = TIME, yobs = DV) |>
    simulated(sim_data, ysim = DV) |>
    binless(optimize = FALSE, lambda = c(2, 4, 2)) |>
    vpcstats()
  expect_snapshot_value(
    plot_summary(vpcplot(vpc)),
    style = "json2",
    tolerance = binless_tol()
  )
})

test_that("current output: continuous binless with corrections, censoring and outliers", {
  obs_data <- make_obs()
  sim_data <- make_sim()
  obs_data$LLOQ <- obs_data[, ifelse(STUDY == "Study A", 50, 25)]
  set.seed(1234)
  vpc <- observed(obs_data, x = TIME, yobs = DV) |>
    simulated(sim_data, ysim = DV) |>
    censoring(blq = DV < LLOQ, lloq = LLOQ) |>
    predcorrect(pred = PRED) |>
    binless(optimize = FALSE, lambda = c(2, 4, 2)) |>
    vpcstats()
  s <- plot_summary(vpcplot(vpc, show.points = TRUE, PI.identify.outlier = TRUE))

  # Which percentile points count as outliers depends on the simulated band,
  # and binless bands differ slightly between machines (see
  # helper-tolerance.R), so points at the band's edge flip. Check the rule
  # here instead, and leave the outlier layer out of the snapshot.
  outliers <- s$layers[[3]]
  st <- as.data.frame(vpc$stats)
  # (which(): where every simulated value is censored the band is NA, and
  # such a point is not an outlier.)
  expected <- st[which(!is.na(st$y) & (st$y < st$lo | st$y > st$hi)), ]
  expect_equal(nrow(outliers), nrow(expected))
  expect_equal(
    outliers[order(outliers$x, outliers$y), c("x", "y")],
    expected[order(expected$x, expected$y), c("x", "y")],
    ignore_attr = TRUE
  )
  s$layers[[3]] <- NULL

  expect_snapshot_value(s, style = "json2", tolerance = binless_tol())
})

test_that("current output: stratified continuous plot is faceted", {
  obs_data <- make_obs()
  sim_data <- make_sim()
  vpc <- observed(obs_data, x = TIME, yobs = DV) |>
    simulated(sim_data, ysim = DV) |>
    stratify(~GENDER) |>
    binning(bin = NTIME) |>
    vpcstats()
  expect_snapshot_value(
    plot_summary(vpcplot(vpc)),
    style = "json2",
    tolerance = 1e-6
  )
  # C12: a stratified continuous plot with facet = TRUE used to fail to build
  # (quoted strata names in the facet formula); it now builds and is pinned.
  expect_snapshot_value(
    plot_summary(vpcplot(vpc, facet = TRUE)),
    style = "json2",
    tolerance = 1e-6
  )
})

test_that("current output: only.median", {
  obs_data <- make_obs()
  sim_data <- make_sim()
  vpc <- observed(obs_data, x = TIME, yobs = DV) |>
    simulated(sim_data, ysim = DV) |>
    binning(bin = NTIME) |>
    vpcstats()
  expect_snapshot_value(
    plot_summary(vpcplot(vpc, only.median = TRUE)),
    style = "json2",
    tolerance = 1e-6
  )
})

test_that("current output: only.outer.pcnl", {
  obs_data <- make_obs()
  sim_data <- make_sim()
  vpc <- observed(obs_data, x = TIME, yobs = DV) |>
    simulated(sim_data, ysim = DV) |>
    binning(bin = NTIME) |>
    vpcstats()
  expect_snapshot_value(
    plot_summary(vpcplot(vpc, only.outer.pcnl = TRUE)),
    style = "json2",
    tolerance = 1e-6
  )
})

test_that("current output: only.median and only.outer.pcnl together is an error", {
  obs_data <- make_obs()
  sim_data <- make_sim()
  vpc <- observed(obs_data, x = TIME, yobs = DV) |>
    simulated(sim_data, ysim = DV) |>
    binning(bin = NTIME) |>
    vpcstats()
  expect_error(
    vpcplot(vpc, only.median = TRUE, only.outer.pcnl = TRUE),
    "can not be TRUE"
  )
})

test_that("current output: prediction-corrected", {
  obs_data <- make_obs()
  sim_data <- make_sim()
  vpc <- observed(obs_data, x = TIME, yobs = DV) |>
    simulated(sim_data, ysim = DV) |>
    binning(bin = NTIME) |>
    predcorrect(pred = PRED) |>
    vpcstats()
  expect_snapshot_value(
    plot_summary(vpcplot(vpc, show.points = TRUE)),
    style = "json2",
    tolerance = 1e-6
  )
})

test_that("current output: censored observations are left out of the points", {
  obs_data <- make_obs()
  sim_data <- make_sim()
  obs_data$LLOQ <- obs_data[, ifelse(STUDY == "Study A", 50, 25)]
  vpc <- observed(obs_data, x = TIME, yobs = DV) |>
    simulated(sim_data, ysim = DV) |>
    censoring(blq = DV < LLOQ, lloq = LLOQ) |>
    binning(bin = NTIME) |>
    vpcstats(qpred = c(0.1, 0.5, 0.9))
  expect_snapshot_value(
    plot_summary(vpcplot(vpc, show.points = TRUE)),
    style = "json2",
    tolerance = 1e-6
  )
})

test_that("current output: categorical with binning", {
  cat_data <- make_cat()
  vpc <- observed(cat_data$obs, x = agemonths, yobs = zlencat) |>
    simulated(cat_data$sim, ysim = DV) |>
    binning(bin = round(agemonths, 0)) |>
    vpcstats(vpc.type = "categorical")
  expect_snapshot_value(
    plot_summary(vpcplot(vpc)),
    style = "json2",
    tolerance = 1e-6
  )
  expect_snapshot_value(
    plot_summary(vpcplot(vpc, facet = TRUE)),
    style = "json2",
    tolerance = 1e-6
  )
})
