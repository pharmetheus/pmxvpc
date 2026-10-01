testthat::local_edition(3)
# The package's own calls to deprecated ggplot2 / tidyselect interfaces would
# otherwise flood the output with warnings that are not what is tested here.
ru_quiet <- function(env = parent.frame()) {
  rlang::local_options(lifecycle_verbosity = "quiet", .frame = env)
}

# Known bugs from the Phase 4 review: reuse of one base object (RO2-RO5, PL10),
# binless after a correction (PC2, RC2, RC3), IDV reference correction with
# x == 0 rows (RC4), unused `...` (AE3), unsorted qpred (PL1), reserved names
# (RO8), size.sim.stat (AE4/PL2) and print() (PL4).
#
# Most are property tests: whatever the numbers are, an analysis built from a
# shared base object must equal the same pipeline built from scratch.

# Observed data (observations only) with a PRED column, and the first `nrep`
# replicates of the simulated data.
ru_obs <- function() {
  obs <- data.table::copy(pmxvpc::obs_data)[MDV == 0]
  obs$PRED <- pmxvpc::sim_data[MDV == 0 & REP == 1, PRED]
  obs
}

ru_sim <- function(nrep = 5) {
  data.table::copy(pmxvpc::sim_data)[MDV == 0 & REP <= nrep]
}

# A fresh base object: observed + simulated, nothing else.
ru_base <- function(obs = ru_obs(), sim = ru_sim()) {
  observed(obs, x = NTIME, yobs = DV, pred = PRED) %>%
    simulated(sim, ysim = DV)
}

# The same with BLQ censoring at 5.
ru_base_blq <- function() {
  ru_base() %>% censoring(blq = DV < 5, lloq = 5)
}

# stats of a binned VPC with Jenks bins
ru_jenks <- function(o, nbins = 5) {
  binning(o, bin = "jenks", nbins = nbins)
}

# The layers of a built plot that carry rectangles (the simulated CIs and the
# bin boundaries).
ru_rect_layers <- function(p) {
  built <- suppressWarnings(ggplot2::ggplot_build(p))
  lapply(
    Filter(function(d) all(c("xmin", "xmax") %in% names(d)), built$data),
    as.data.frame
  )
}

# ---- RO2: censoring() on a shared base -------------------------------------

test_that("known bug RO2: censoring() one branch leaves another branch built from the same base unchanged", {
  ru_quiet()
  base <- ru_base()
  b1 <- ru_jenks(base)
  # Censoring the shared base must not reach b1.
  oc <- censoring(base, blq = DV < 5, lloq = 5)
  expect_true(any(oc$obs$blq)) # the censored branch itself is censored

  fresh <- ru_base() %>%
    ru_jenks() %>%
    vpcstats()
  s_b1 <- vpcstats(b1)

  expect_equal(sum(b1$obs$blq), 0)
  expect_null(s_b1$pctblq)
  expect_equal(s_b1$stats, fresh$stats)
})

test_that("known bug RO2: censoring() a base leaves the base itself uncensored", {
  ru_quiet()
  base <- ru_base()
  censoring(base, blq = DV < 5, lloq = 5)
  expect_false(any(base$obs$blq))
})

test_that("known bug RO2: a blq or lloq vector of the wrong length is an error", {
  ru_quiet()
  obs <- ru_obs()
  base <- ru_base(obs)
  n <- nrow(obs)
  # Neither length 1 nor nrow(obs): today the vector is recycled silently.
  short_blq <- obs$DV[1:275] < 5
  expect_error(censoring(base, blq = short_blq, lloq = 5))
  expect_error(suppressWarnings(censoring(base, blq = DV < 5, lloq = c(5, 6, 7))))
  # Control: lengths 1 and nrow(obs) stay valid.
  expect_error(censoring(base, blq = obs$DV < 5, lloq = rep(5, n)), NA)
})

# ---- RO3: predcorrect() on a shared base -----------------------------------

test_that("known bug RO3: a second predcorrect() on the same base leaves the first corrected object unchanged", {
  ru_quiet()
  mk <- function() ru_base() %>% ru_jenks()
  base <- mk()
  o_lin <- predcorrect(base)
  o_log <- predcorrect(base, log = TRUE)
  expect_true(o_log$cor.log) # the second correction is the additive one

  fresh <- mk() %>%
    predcorrect() %>%
    vpcstats()
  s_lin <- vpcstats(o_lin)

  expect_equal(s_lin$stats, fresh$stats)
})

test_that("known bug RO3: predcorrect() on a base does not add ypc to the base", {
  ru_quiet()
  base <- ru_base() %>% ru_jenks()
  predcorrect(base)
  expect_false("ypc" %in% names(base$obs))
})

# ---- RO4: binning() on a shared base ---------------------------------------

test_that("known bug RO4: a second binning() on the same base leaves the first object's bininfo() unchanged", {
  ru_quiet()
  mk <- function(nbins) {
    ru_base() %>% binning(bin = "jenks", nbins = nbins, by.strata = FALSE)
  }
  base <- ru_base()
  o1 <- binning(base, bin = "jenks", nbins = 3, by.strata = FALSE)
  binning(base, bin = "jenks", nbins = 8, by.strata = FALSE)

  expect_equal(bininfo(o1), bininfo(mk(3)))
})

test_that("known bug RO4: a second binning() on the same base leaves the first plot's bin boundaries unchanged", {
  ru_quiet()
  base <- ru_base()
  o1 <- binning(base, bin = "jenks", nbins = 3, by.strata = FALSE) %>%
    vpcstats()
  binning(base, bin = "jenks", nbins = 8, by.strata = FALSE)
  fresh <- ru_base() %>%
    binning(bin = "jenks", nbins = 3, by.strata = FALSE) %>%
    vpcstats()

  after <- ru_rect_layers(vpcplot(o1, show.boundaries = TRUE))
  before <- ru_rect_layers(vpcplot(fresh, show.boundaries = TRUE))
  expect_equal(after, before)
})

# ---- RO5 (+PC6): binless vpcstats() with BLQ on a shared base --------------

# A BLQ base on which a binless VPC has been computed already. Every
# comparison below starts from its own such base, so that the binned
# comparisons do not contaminate each other through binning() (RO4).
ru_after_binless <- function() {
  base <- ru_base_blq()
  invisible(
    base %>%
      binless(optimize = FALSE, lambda = c(2, 2, 2)) %>%
      vpcstats()
  )
  base
}

test_that("known bug RO5: a binless BLQ vpcstats() leaves a later binned VPC from the same base unchanged", {
  ru_quiet()
  reused <- ru_after_binless() %>%
    binning(bin = NTIME) %>%
    vpcstats()
  fresh <- ru_base_blq() %>%
    binning(bin = NTIME) %>%
    vpcstats()
  expect_equal(reused$stats, fresh$stats)
})

test_that("known bug RO5: a binless BLQ vpcstats() leaves a later prediction-corrected VPC from the same base unchanged", {
  ru_quiet()
  # The stored o$pred is not reordered with obs/sim, so the correction is
  # applied to the wrong rows.
  reused <- ru_after_binless() %>%
    ru_jenks() %>%
    predcorrect() %>%
    vpcstats()
  fresh <- ru_base_blq() %>%
    ru_jenks() %>%
    predcorrect() %>%
    vpcstats()
  expect_equal(reused$stats, fresh$stats)
})

test_that("known bug RO5: a binless BLQ vpcstats() does not reorder the base's observed data", {
  ru_quiet()
  base <- ru_base_blq()
  x_before <- data.table::copy(base$obs$x)
  invisible(
    base %>%
      binless(optimize = FALSE, lambda = c(2, 2, 2)) %>%
      vpcstats()
  )
  expect_identical(base$obs$x, x_before)
})

# ---- stratify() and vpcstats() on a shared base ----------------------------

test_that("stratify() on a base does not add the stratification columns to the base", {
  ru_quiet()
  base <- ru_base()
  before <- data.table::copy(base$obs)
  stratify(base, ~GENDER)
  expect_equal(base$obs, before)
})

test_that("vpcstats() of a BLQ pcVPC leaves the simdata of its input unchanged", {
  ru_quiet()
  obs <- ru_obs()
  sim <- ru_sim()
  obs$LLOQ <- sim$LLOQ <- 5
  vpc <- observed(obs, x = NTIME, yobs = DV, pred = PRED) %>%
    simulated(sim, ysim = DV) %>%
    censoring(blq = DV < LLOQ, lloq = LLOQ) %>%
    binning(bin = "jenks", nbins = 5) %>%
    predcorrect()
  before <- data.table::copy(vpc$simdata)
  suppressWarnings(vpcstats(vpc))
  expect_equal(vpc$simdata, before)
})

# ---- PL10: vpcplot() modifies the caller's stats ---------------------------

test_that("known bug PL10: vpcplot(PI.identify.outlier = TRUE) does not add columns to a binless object's stats", {
  ru_quiet()
  v <- ru_base() %>%
    binless(optimize = FALSE, lambda = c(2, 2, 2)) %>%
    vpcstats()
  # data.table column names change by reference, so snapshot a copy
  before <- data.table::copy(names(v$stats))
  suppressWarnings(vpcplot(v, PI.identify.outlier = TRUE))
  expect_identical(names(v$stats), before)
})

test_that("known bug PL10: vpcplot(smooth = TRUE, PI.identify.outlier = TRUE) does not add columns to a binned object's stats", {
  ru_quiet()
  v <- ru_base() %>%
    ru_jenks() %>%
    vpcstats()
  before <- data.table::copy(names(v$stats))
  suppressWarnings(vpcplot(v, smooth = TRUE, PI.identify.outlier = TRUE))
  expect_identical(names(v$stats), before)
})

# ---- PC2 (+RC2, RC3): binless after a correction ---------------------------

# NOTE: a binless fit with loess.ypc = TRUE fails today with "object 'obs' not
# found" (known bug B5, tested in test-known-bugs.R), so the PC2 expectations
# below fail for two reasons until both B5 and PC2 are fixed. Errors are
# captured so that they show up as failed expectations.
test_that("known bug PC2: binless() after predcorrect() uses the LOESS correction automatically", {
  ru_quiet()
  mk <- function() ru_base() %>% predcorrect()
  fit <- function(o, ...) {
    tryCatch(
      vpcstats(binless(o, optimize = FALSE, lambda = c(2, 2, 2), ...))$stats,
      error = function(e) conditionMessage(e)
    )
  }
  auto <- fit(mk())
  uncorrected <- fit(ru_base())

  # Decided behaviour: LOESS switched on automatically (as upstream 1.5.0), so
  # the automatic fit equals the explicit loess.ypc = TRUE fit.
  explicit <- fit(mk(), loess.ypc = TRUE)
  expect_known_bug(
    expect_equal(auto, explicit),
    id = "PC2"
  )
  expect_known_bug(
    expect_false(isTRUE(all.equal(auto, uncorrected))),
    id = "PC2"
  )
})

# Reference-corrected data: the synthetic builder of test-regress-rcvpc.R.
ru_rc_data <- function(log_scale = FALSE, n_id = 8, times = c(1, 2, 4, 8),
                       nrep = 6) {
  set.seed(20240601)
  obs <- data.frame(
    ID = rep(seq_len(n_id), each = length(times)),
    TIME = rep(times, n_id)
  )
  n <- nrow(obs)
  obs$PRED <- 10 * exp(-0.15 * obs$TIME) + 1
  obs$DV <- obs$PRED * exp(rnorm(n, 0, 0.3))
  make_sim <- function(tshift, scale) {
    s <- obs[rep(seq_len(n), nrep), c("ID", "TIME", "PRED")]
    s$TIME <- (s$TIME + tshift) * exp(rnorm(n * nrep, 0, 0.1))
    s$PRED <- scale * 10 * exp(-0.15 * s$TIME) + 1
    s$REP <- rep(seq_len(nrep), each = n)
    s$REF <- rep(seq_len(n), nrep)
    s$DV <- s$PRED * exp(rnorm(n * nrep, 0, 0.3))
    s
  }
  sdata <- make_sim(0, 1)
  refdata <- make_sim(0.5, 1.2)
  pred_sim <- sdata
  pred_sim$TIME <- sdata$TIME * 0.95
  pred_ref <- refdata
  pred_ref$TIME <- refdata$TIME * 1.1
  if (log_scale) {
    for (nm in c("DV", "PRED")) {
      obs[[nm]] <- log(obs[[nm]])
      sdata[[nm]] <- log(sdata[[nm]])
      refdata[[nm]] <- log(refdata[[nm]])
    }
  }
  list(
    obs = obs, sim = sdata, ref = refdata,
    pred_sim = pred_sim, pred_ref = pred_ref
  )
}

test_that("known bug PC2/RC2: binless() after refcorrect() is an error", {
  ru_quiet()
  d <- ru_rc_data()
  o <- observed(d$obs, x = TIME, yobs = DV) %>%
    simulated(d$sim, ysim = DV) %>%
    refcorrect(refdata = d$ref, yref = DV, xref = TIME, ypred = PRED)
  # The binless fit uses y, not the reference-corrected ypc, so today this
  # returns an uncorrected VPC labelled "Reference Corrected". The error may
  # come from binless() or from vpcstats().
  expect_known_bug(
    expect_error(
      o %>%
        binless(optimize = FALSE, lambda = c(2, 2, 2)) %>%
        vpcstats()
    ),
    id = "RC2"
  )
})

# ---- RC3: sim x after refcorrect() without IDV correction ------------------

test_that("known bug RC3: refcorrect() without IDV correction keeps each simulated row's x equal to the observed x of its row", {
  ru_quiet()
  d <- ru_rc_data()
  nrep <- nrow(d$sim) / nrow(d$obs)

  # (a) x = TIME. The reference times differ from the observed ones, and sim x
  # is taken from the reference data today.
  oa <- observed(d$obs, x = TIME, yobs = DV) %>%
    simulated(d$sim, ysim = DV) %>%
    refcorrect(refdata = d$ref, yref = DV, xref = TIME, ypred = PRED)
  expect_known_bug(
    expect_equal(oa$sim$x, rep(oa$obs$x, nrep)),
    id = "RC3"
  )

  # (b) x is a transform of xref (the vignette pattern): obs x in days, sim x
  # in hours today.
  ob <- observed(d$obs, x = TIME / 24, yobs = DV) %>%
    simulated(d$sim, ysim = DV) %>%
    refcorrect(refdata = d$ref, yref = DV, xref = TIME, ypred = PRED)
  expect_known_bug(
    expect_equal(ob$sim$x, rep(ob$obs$x, nrep)),
    id = "RC3"
  )
})

# ---- RC4 (+RO7): IDV_refcorr = TRUE with x == 0 records --------------------

# Eight subjects, times 0, 1, 2, 4, 8: 40 rows, 8 of them at x == 0, which the
# IDV correction drops from o$obs and o$sim (32 rows) but not from o$data.
ru_rc_idv <- function() {
  d <- ru_rc_data(times = c(0, 1, 2, 4, 8))
  d$obs$GRP <- rep(c("A", "B"), length.out = nrow(d$obs))
  d$obs$NTIME <- d$obs$TIME
  d$mk <- function() {
    observed(d$obs, x = TIME, yobs = DV) %>%
      simulated(d$sim, ysim = DV) %>%
      refcorrect(
        refdata = d$ref, yref = DV, xref = TIME, ypred = PRED,
        PRED_simdata = d$pred_sim, PRED_refdata = d$pred_ref,
        IDV_refcorr = TRUE
      )
  }
  d
}

test_that("known bug RC4: censoring() after refcorrect(IDV_refcorr = TRUE) flags exactly the rows below the limit", {
  ru_quiet()
  d <- ru_rc_idv()
  # Today the first 32 flags of the 40-row data are recycled onto the 32
  # remaining rows: 13 of 32 flags disagree with y < 5. Once censoring()
  # checks the flag length, the call errors instead; either way the result is
  # captured so that a failure is reported as a failed expectation.
  res <- tryCatch(
    {
      o <- d$mk() %>% censoring(blq = DV < 5, lloq = 5)
      list(flagged = o$obs$blq, below = o$obs$y < 5)
    },
    error = function(e) list(flagged = conditionMessage(e), below = NA)
  )
  expect_known_bug(
    expect_equal(res$flagged, res$below),
    id = "RC4"
  )
})

test_that("known bug RC4: stratify() and binning(bin = column) work after refcorrect(IDV_refcorr = TRUE)", {
  ru_quiet()
  d <- ru_rc_idv()
  expect_known_bug(
    expect_error(suppressWarnings(d$mk() %>% stratify(~GRP)), NA),
    id = "RC4"
  )
  expect_known_bug(
    expect_error(d$mk() %>% binning(bin = NTIME) %>% vpcstats(), NA),
    id = "RC4"
  )
  # stratify() before refcorrect(): o$strat keeps 40 rows (RO7)
  expect_known_bug(
    expect_error(
      observed(d$obs, x = TIME, yobs = DV) %>%
        simulated(d$sim, ysim = DV) %>%
        stratify(~GRP) %>%
        refcorrect(
          refdata = d$ref, yref = DV, xref = TIME, ypred = PRED,
          PRED_simdata = d$pred_sim, PRED_refdata = d$pred_ref,
          IDV_refcorr = TRUE
        ) %>%
        binning(bin = "breaks", breaks = c(0, 1.5, 3, 6, 12)) %>%
        vpcstats(),
      NA
    ),
    id = "RC4"
  )
})

# ---- AE3: unused `...` swallows misspelt arguments -------------------------

test_that("known bug AE3: misspelt or unknown named arguments are an error", {
  ru_quiet()
  obs <- ru_obs()
  sim <- ru_sim()
  base <- ru_base(obs, sim)
  v <- base %>%
    ru_jenks() %>%
    vpcstats()

  expect_known_bug(
    expect_error(vpcplot(v, only.medan = TRUE)),
    id = "AE3"
  )
  expect_known_bug(
    expect_error(censoring(base, BLQ = DV < 5, lloq = 5)),
    id = "AE3"
  )
  expect_known_bug(
    expect_error(binless(base, qpred = c(0.1, 0.5, 0.9))),
    id = "AE3"
  )
  expect_known_bug(
    expect_error(vpcstats(ru_jenks(base), foo = 1)),
    id = "AE3"
  )
  expect_known_bug(
    expect_error(simulated(observed(obs, x = NTIME, yobs = DV), sim, ysim = DV, foo = 1)),
    id = "AE3"
  )
  expect_known_bug(
    expect_error(predcorrect(base, pred = PRED, logg = TRUE)),
    id = "AE3"
  )
})

# ---- PL1 (+AE5, PC11): unsorted qpred --------------------------------------

test_that("known bug PL1: with qpred = c(0.5, 0.05, 0.95) only.median draws the median and only.outer.pcnl keeps the outer percentiles", {
  ru_quiet()
  v <- ru_base() %>%
    ru_jenks(nbins = 4) %>%
    vpcstats(qpred = c(0.5, 0.05, 0.95))
  y_of <- function(q) sort(v$stats[qname == q, y])

  # equivalently: the levels are ordered ascending
  expect_known_bug(
    expect_identical(levels(v$stats$qname), c("q0.05", "q0.5", "q0.95")),
    id = "PL1"
  )

  # The observed-statistic lines of the plot are the layers with a y and a
  # linetype column.
  line_y <- function(p) {
    built <- ggplot2::ggplot_build(p)
    ys <- lapply(
      Filter(function(d) all(c("y", "linetype") %in% names(d)), built$data),
      function(d) d$y
    )
    sort(unique(unlist(ys)))
  }

  expect_known_bug(
    expect_equal(line_y(vpcplot(v, only.median = TRUE)), y_of("q0.5")),
    id = "PL1"
  )
  expect_known_bug(
    expect_equal(
      line_y(vpcplot(v, only.outer.pcnl = TRUE)),
      sort(c(y_of("q0.05"), y_of("q0.95")))
    ),
    id = "PL1"
  )
})

# ---- RO8: reserved names in stratify() -------------------------------------

test_that("known bug RO8: stratify() on a column named alq or uloq is an error, as for blq", {
  ru_quiet()
  obs <- ru_obs()
  obs$alq <- rep(c("a", "b"), length.out = nrow(obs))
  obs$uloq <- rep(c("c", "d"), length.out = nrow(obs))
  obs$blq <- rep(c("e", "f"), length.out = nrow(obs))
  base <- observed(obs, x = NTIME, yobs = DV, pred = PRED) %>%
    simulated(ru_sim(), ysim = DV)

  # control: blq is reserved already
  expect_error(stratify(base, ~blq), "must not include")
  expect_known_bug(
    expect_error(stratify(base, ~alq), "must not include"),
    id = "RO8"
  )
  expect_known_bug(
    expect_error(stratify(base, ~uloq), "must not include"),
    id = "RO8"
  )
})

# ---- AE4 / PL2: size.sim.stat ----------------------------------------------

# All line widths found in the layers of a built plot.
ru_widths <- function(p) {
  built <- suppressWarnings(ggplot2::ggplot_build(p))
  unlist(lapply(built$data, function(d) {
    d[[intersect(c("linewidth", "size"), names(d))[1]]]
  }))
}

test_that("known bug AE4/PL2: vpcplot(size.sim.stat =) sets the width of the simulated-statistic lines (binning)", {
  ru_quiet()
  v <- ru_base() %>%
    ru_jenks() %>%
    vpcstats()
  expect_false(3 %in% ru_widths(vpcplot(v)))
  expect_known_bug(
    expect_true(3 %in% ru_widths(vpcplot(v, size.sim.stat = 3))),
    id = "AE4"
  )
})

test_that("known bug AE4/PL2: vpcplot(size.sim.stat =) sets the width of the simulated-statistic lines (binless)", {
  ru_quiet()
  v <- ru_base() %>%
    binless(optimize = FALSE, lambda = c(2, 2, 2)) %>%
    vpcstats()
  expect_false(3 %in% ru_widths(vpcplot(v)))
  expect_known_bug(
    expect_true(3 %in% ru_widths(vpcplot(v, size.sim.stat = 3))),
    id = "AE4"
  )
})

# ---- PL4: print() of a prediction-corrected VPC ----------------------------

test_that("known bug PL4: print() puts a space between 'corrected' and 'VPC'", {
  ru_quiet()
  v <- ru_base() %>%
    ru_jenks() %>%
    predcorrect() %>%
    vpcstats()
  out <- paste(capture.output(print(v)), collapse = "\n")
  expect_match(out, "Prediction corrected") # control
  expect_known_bug(
    expect_false(grepl("correctedVPC", out, fixed = TRUE)),
    id = "PL4"
  )
})
