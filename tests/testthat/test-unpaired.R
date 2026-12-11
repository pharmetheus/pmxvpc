# simulated(paired = FALSE): simulated data with rows of their own. The
# simulated rows have their own time, replicate, strata, bins, limits and
# PRED, and their number need not be a multiple of the observed rows.

testthat::local_edition(3)

# Paired data declared as unpaired ---------------------------------------------

test_that("paired data declared as unpaired give the statistics of the paired pipeline", {
  r <- unpaired_both(function(o) vpcstats(binning(o, bin = NTIME)))
  expect_same_vpc(r)
  expect_false(is.null(r$u$stats))
})

test_that("paired data declared as unpaired give the same statistics with bins from a binning method", {
  expect_same_vpc(unpaired_both(function(o) vpcstats(binning(o, bin = "jenks", nbins = 6))))
  expect_same_vpc(unpaired_both(function(o) vpcstats(binning(o, bin = "breaks", breaks = c(1, 3, 6, 10)))))
  expect_same_vpc(unpaired_both(function(o) vpcstats(binning(o, bin = "pam", nbins = 5, altx = NTIME))))
})

test_that("paired data declared as unpaired give the same statistics with stratification", {
  expect_same_vpc(unpaired_both(function(o) vpcstats(binning(stratify(o, ~GENDER), bin = NTIME))))
  expect_same_vpc(unpaired_both(function(o) {
    vpcstats(binning(stratify(o, GENDER ~ STUDY), bin = "jenks", nbins = 4))
  }))
  expect_same_vpc(unpaired_both(function(o) {
    o <- stratify(o, ~GENDER)
    o <- binning(o, stratum = list(GENDER = "M"), bin = "jenks", nbins = 5)
    o <- binning(o, stratum = list(GENDER = "F"), bin = "jenks", nbins = 3)
    vpcstats(o)
  }))
})

test_that("binning one stratum at a time gives no warning about the strata still to bin", {
  d <- unpaired_bundled()
  o <- simulated(
    observed(d$obs, x = TIME, yobs = DV), d$sim,
    ysim = DV, paired = FALSE, xsim = TIME, repl = REP
  )
  o <- stratify(o, ~GENDER)
  expect_warning(o <- binning(o, stratum = list(GENDER = "M"), bin = "jenks", nbins = 5), NA)
  expect_warning(o <- binning(o, stratum = list(GENDER = "F"), bin = NTIME), NA)
  expect_false(anyNA(o$.simstratbin$bin))
})

test_that("paired data declared as unpaired give the same statistics with censoring", {
  r <- unpaired_both(function(o) {
    vpcstats(binning(stratify(censoring(o, blq = DV < LLOQ, lloq = LLOQ), ~STUDY), bin = NTIME))
  })
  expect_same_vpc(r)
  expect_false(is.null(r$u$pctblq))
  expect_true(anyNA(r$u$stats$y))
  expect_same_vpc(unpaired_both(function(o) vpcstats(binning(censoring(o, lloq = 1.5), bin = NTIME))))
  # limits given to observed() are read from the simulated data as well
  expect_same_vpc(unpaired_both(function(o) vpcstats(binning(o, bin = NTIME)), lloq = LLOQ))
})

test_that("paired data declared as unpaired give the same statistics with prediction correction", {
  expect_same_vpc(unpaired_both(function(o) {
    vpcstats(predcorrect(binning(stratify(o, ~GENDER), bin = NTIME), pred = PRED))
  }))
  # correction declared before binning(), and the PRED given to observed()
  expect_same_vpc(unpaired_both(function(o) vpcstats(binning(predcorrect(o), bin = NTIME)), pred = PRED))
  # with censoring
  r <- unpaired_both(function(o) {
    o <- censoring(o, blq = DV < LLOQ, lloq = LLOQ)
    vpcstats(predcorrect(binning(stratify(o, ~STUDY), bin = NTIME), pred = PRED))
  })
  expect_same_vpc(r)
  expect_false(is.null(r$u$obs$ypc))
  # the choice of the median PRED makes no difference when the rows are paired
  for (m in c("observed", "each")) {
    expect_same_vpc(unpaired_both(function(o) {
      vpcstats(predcorrect(binning(o, bin = NTIME), pred = PRED, median.pred = m))
    }))
  }
})

# Rows of their own -------------------------------------------------------------

test_that("unpaired rows give the percentiles computed by hand over the rows of each bin", {
  d <- unpaired_hand()
  vpc <- vpcstats(binning(unpaired_hand_vpc(d), bin = VISIT))
  expect_equal(
    stats_frame(vpc),
    hand_stats(d$od$DV, d$od$VISIT, d$sd$DV, d$sd$VISIT, d$sd$REP),
    ignore_attr = TRUE
  )
  # the simulated rows are not a multiple of the observed rows
  expect_identical(nrow(vpc$sim), 24L)
  expect_identical(nrow(vpc$obs), 8L)
})

test_that("with a binning method a simulated row gets the bin whose interval holds its time", {
  d <- unpaired_hand()
  # every simulated time is inside the observed range
  d$sd$TIME <- pmin(pmax(d$sd$TIME, 0.9), 2.2)
  vpc <- vpcstats(binning(unpaired_hand_vpc(d), bin = "centers", centers = c(1, 2)))
  # the bins are 0.9 to 1.55 and 1.55 to 2.2
  simbin <- ifelse(d$sd$TIME < 1.55, 1, 2)
  expect_equal(
    stats_frame(vpc),
    hand_stats(d$od$DV, d$od$VISIT, d$sd$DV, simbin, d$sd$REP),
    ignore_attr = TRUE
  )
})

test_that("simulated rows outside all bins are left out and counted in a warning", {
  d <- unpaired_hand()
  # the times 0.8 and 2.3 of each replicate are outside the observed range
  outside <- d$sd$TIME < 0.9 | d$sd$TIME > 2.2
  expect_identical(sum(outside), 6L)
  expect_warning(
    vpc <- binning(unpaired_hand_vpc(d), bin = "centers", centers = c(1, 2)),
    "6 of the 24 simulated rows are outside all bins"
  )
  vpc <- vpcstats(vpc)
  inside <- d
  inside$sd <- d$sd[!outside, ]
  expect_silent(ref <- vpcstats(binning(unpaired_hand_vpc(inside), bin = "centers", centers = c(1, 2))))
  expect_equal(stats_frame(vpc), stats_frame(ref))
  # a bin value that the observed data do not have is outside all bins as well
  d$sd$VISIT[d$sd$VISIT == 2 & d$sd$ID == 3] <- 3
  expect_warning(
    vpc <- binning(unpaired_hand_vpc(d), bin = VISIT),
    "3 of the 24 simulated rows are outside all bins"
  )
  expect_identical(levels(vpcstats(vpc)$stats$bin), c("1", "2"))
})

test_that("the three choices of the median PRED give the corrected values computed by hand", {
  d <- unpaired_hand()
  # medians of PRED: observed 11 (visit 1) and 3 (visit 2); simulated 30 and 6
  omed <- c(11, 3)[d$od$VISIT]
  smed <- c(30, 6)[d$sd$VISIT]
  run <- function(...) predcorrect(binning(unpaired_hand_vpc(d), bin = VISIT), pred = PRED, ...)
  vpc <- run()
  expect_equal(vpc$obs$ypc, c(30, 6)[d$od$VISIT] / d$od$PRED * d$od$DV)
  expect_equal(vpc$sim$ypc, smed / d$sd$PRED * d$sd$DV)
  expect_equal(run(median.pred = "simulated")$obs$ypc, vpc$obs$ypc)
  vpc <- run(median.pred = "observed")
  expect_equal(vpc$obs$ypc, omed / d$od$PRED * d$od$DV)
  expect_equal(vpc$sim$ypc, c(11, 3)[d$sd$VISIT] / d$sd$PRED * d$sd$DV)
  vpc <- run(median.pred = "each")
  expect_equal(vpc$obs$ypc, omed / d$od$PRED * d$od$DV)
  expect_equal(vpc$sim$ypc, smed / d$sd$PRED * d$sd$DV)
  # on the log scale the correction is additive
  vpc <- run(log = TRUE)
  expect_equal(vpc$sim$ypc, (smed - d$sd$PRED) + d$sd$DV)
  # declared before binning(), the correction is redone with the bins
  early <- binning(predcorrect(unpaired_hand_vpc(d), pred = PRED, median.pred = "each"), bin = VISIT)
  expect_equal(early$sim$ypc, smed / d$sd$PRED * d$sd$DV)
  expect_equal(early$obs$ypc, omed / d$od$PRED * d$od$DV)
  expect_error(run(median.pred = "mean"), "median.pred")
})

# Dropout -------------------------------------------------------------------------

test_that("with unpaired rows, records after dropout that are absent and that are flagged give the same statistics", {
  d <- unpaired_hand()
  d$od$MISS <- c(0, 0, 0, 0, 0, 0, 1, 1)
  d$sd$MISS <- rep(c(0, 0, 0, 1, 0, 1, 0, 0), 3)
  d$sd$MISS[d$sd$REP == 2 & d$sd$VISIT == 2] <- 1
  absent <- list(od = d$od[d$od$MISS == 0, ], sd = d$sd[d$sd$MISS == 0, ])
  flagged <- dropout(unpaired_hand_vpc(d), obs = MISS == 1, sim = MISS == 1)
  a <- vpcstats(binning(flagged, bin = VISIT))
  b <- vpcstats(binning(unpaired_hand_vpc(absent), bin = VISIT))
  expect_equal(stats_frame(a), stats_frame(b))
  # the flagged values do change the statistics when they are not declared
  plain <- vpcstats(binning(unpaired_hand_vpc(d), bin = VISIT))
  expect_false(isTRUE(all.equal(stats_frame(plain), stats_frame(b))))
  # replicate 2 has no value left at visit 2 and is left out of the interval
  expect_equal(stats_frame(a), hand_stats(
    absent$od$DV, absent$od$VISIT, absent$sd$DV, absent$sd$VISIT, absent$sd$REP
  ), ignore_attr = TRUE)
  # with prediction correction, whichever comes first
  a <- vpcstats(predcorrect(binning(flagged, bin = VISIT), pred = PRED))
  b <- vpcstats(predcorrect(binning(unpaired_hand_vpc(absent), bin = VISIT), pred = PRED))
  expect_equal(stats_frame(a), stats_frame(b))
  late <- binning(predcorrect(unpaired_hand_vpc(d), pred = PRED), bin = VISIT)
  late <- vpcstats(dropout(late, obs = MISS == 1, sim = MISS == 1))
  expect_equal(stats_frame(late), stats_frame(b))
  # and with the median PRED of the observed rows, or of each data set
  for (m in c("observed", "each")) {
    a <- vpcstats(predcorrect(binning(flagged, bin = VISIT), pred = PRED, median.pred = m))
    b <- vpcstats(predcorrect(binning(unpaired_hand_vpc(absent), bin = VISIT), pred = PRED, median.pred = m))
    expect_equal(stats_frame(a), stats_frame(b))
  }
})

test_that("a bin with observed rows and no simulated rows keeps its observed percentiles", {
  d <- unpaired_hand()
  d$od$LLOQ <- 1.5
  d$sd$LLOQ <- 1.5
  d$sd <- d$sd[d$sd$VISIT == 1, ]
  expect_warning(
    vpc <- vpcstats(binning(censoring(unpaired_hand_vpc(d), lloq = LLOQ), bin = VISIT)),
    NA
  )
  s <- stats_frame(vpc)
  expect_identical(s$bin, rep(c(1, 2), each = 3))
  # observed values of visit 2: BLQ, 2, 3, 4
  expect_equal(s$y[s$bin == 2], c(NA, 2.5, 3.85))
  expect_true(all(is.na(s$lo[s$bin == 2]) & is.na(s$md[s$bin == 2]) & is.na(s$hi[s$bin == 2])))
  blq <- as.data.frame(vpc$pctblq)
  expect_equal(blq$y, c(0, 25))
  expect_true(is.na(blq$md[2]))
})

test_that("with unpaired rows one flag is enough and pctmiss is not computed", {
  d <- unpaired_hand()
  d$sd$MISS <- rep(c(0, 0, 0, 1, 0, 1, 0, 0), 3)
  vpc <- dropout(unpaired_hand_vpc(d), sim = MISS == 1)
  expect_identical(sum(vpc$sim$miss), 6L)
  expect_null(vpc$obs$miss)
  vpc <- vpcstats(binning(vpc, bin = VISIT))
  expect_null(vpc$pctmiss)
  d$od$MISS <- c(0, 0, 0, 0, 0, 0, 1, 1)
  vpc <- dropout(unpaired_hand_vpc(d), obs = MISS == 1)
  expect_identical(sum(vpc$obs$miss), 2L)
  expect_null(vpc$sim$miss)
  expect_error(dropout(unpaired_hand_vpc(d)), "at least one of `obs` and `sim`")
  # with paired rows both flags are still required
  expect_error(
    dropout(simulated(observed(d$od, x = TIME, yobs = DV), d$sd, ysim = DV), obs = MISS == 1),
    "`sim` must be given"
  )
})

# Censoring -----------------------------------------------------------------------

test_that("an unpaired simulated value is censored against the limit of its own row", {
  d <- unpaired_hand()
  d$od$LLOQ <- 1.5
  # the simulated rows of subject 1 at visit 2 have a limit of 5.5
  d$sd$LLOQ <- ifelse(d$sd$VISIT == 2 & d$sd$ID == 1, 5.5, 0)
  vpc <- vpcstats(binning(censoring(unpaired_hand_vpc(d), lloq = LLOQ), bin = VISIT))
  blq <- as.data.frame(vpc$pctblq)
  # visit 2: one of four observed values is below 1.5; in every replicate
  # the value of subject 1 (5, 1 and 2) is below 5.5, one of three values
  expect_equal(blq$y, c(0, 25))
  expect_equal(blq$lo[2], 100 / 3)
  expect_equal(blq$hi[2], 100 / 3)
  # with the limit of the observed rows, only replicate 2 has a value below it
  d$sd$LLOQ <- 1.5
  ref <- vpcstats(binning(censoring(unpaired_hand_vpc(d), lloq = LLOQ), bin = VISIT))
  expect_equal(as.data.frame(ref$pctblq)$md[2], 0)
  expect_equal(as.data.frame(ref$pctblq)$hi[2], 0.9 * 100 / 3)
})

test_that("the percentiles are blanked at the highest limit of the bin over both data sets", {
  d <- unpaired_hand()
  d$od$LLOQ <- 1.5
  d$sd$LLOQ <- 1.5
  ref <- stats_frame(vpcstats(binning(censoring(unpaired_hand_vpc(d), lloq = LLOQ), bin = VISIT)))
  # observed values of visit 2: BLQ, 2, 3, 4; the median 2.5 is above 1.5
  expect_equal(ref$y[ref$bin == 2 & ref$qname == "q0.5"], 2.5)
  d$sd$LLOQ <- ifelse(d$sd$VISIT == 2 & d$sd$ID == 1, 5.5, 0)
  vpc <- stats_frame(vpcstats(binning(censoring(unpaired_hand_vpc(d), lloq = LLOQ), bin = VISIT)))
  expect_true(all(is.na(vpc$y[vpc$bin == 2])))
  expect_false(anyNA(vpc$y[vpc$bin == 1]))
})

# Declaration and errors -------------------------------------------------------------

test_that("simulated(paired = FALSE) needs the time and the replicate of the simulated rows", {
  d <- unpaired_hand()
  o <- observed(d$od, x = TIME, yobs = DV)
  expect_error(simulated(o, d$sd, ysim = DV, paired = FALSE, repl = REP), "`xsim` must be specified")
  expect_error(simulated(o, d$sd, ysim = DV, paired = FALSE, xsim = TIME), "`repl` must be specified")
  expect_error(
    simulated(o, d$sd, ysim = DV, paired = FALSE, xsim = TIME, repl = REP, check = c(ID, TIME)),
    "`check` cannot be used with paired = FALSE"
  )
  expect_error(simulated(o, d$sd, ysim = DV, paired = NA, xsim = TIME, repl = REP), "`paired` must be TRUE or FALSE")
  d$sd$REP[3] <- NA
  expect_error(
    simulated(o, d$sd, ysim = DV, paired = FALSE, xsim = TIME, repl = REP),
    "`repl` has missing values"
  )
})

test_that("xsim and repl are not accepted with paired rows", {
  d <- dropout_hand()
  o <- observed(d$od, x = TIME, yobs = DV)
  expect_error(simulated(o, d$sd, ysim = DV, xsim = TIME), "`xsim` and `repl` are for paired = FALSE")
  expect_error(simulated(o, d$sd, ysim = DV, repl = REP), "`xsim` and `repl` are for paired = FALSE")
})

test_that("with unpaired rows the strata, the bins and the corrections are declared after simulated()", {
  d <- unpaired_hand()
  d$od$ARM <- "a"
  d$sd$ARM <- "a"
  unp <- function(o) simulated(o, d$sd, ysim = DV, paired = FALSE, xsim = TIME, repl = REP)
  o <- observed(d$od, x = TIME, yobs = DV)
  expect_error(unp(stratify(o, ~ARM)), "stratify\\(\\) must come after simulated\\(paired = FALSE\\)")
  expect_error(unp(binning(o, bin = VISIT)), "binning\\(\\) must come after simulated\\(paired = FALSE\\)")
})

test_that("with unpaired rows a variable that the simulated data lack is an error", {
  d <- unpaired_hand()
  d$od$ARM <- rep(c("a", "b"), 4)
  d$od$LLOQ <- 1
  vpc <- unpaired_hand_vpc(d)
  expect_error(stratify(vpc, ~ARM), "stratification.*simulated data")
  expect_error(censoring(vpc, lloq = LLOQ), "`lloq`.*simulated data")
  expect_error(censoring(vpc, uloq = LLOQ * 100), "`uloq`.*simulated data")
  expect_error(binning(vpc, bin = ARM), "`bin`.*simulated data")
  d$sd$PRED <- NULL
  vpc <- unpaired_hand_vpc(d)
  expect_error(predcorrect(vpc, pred = PRED), "`pred`.*simulated data")
  # also when the variable is given to observed()
  expect_error(unpaired_hand_vpc(d, pred = PRED), "`pred`.*simulated data")
  expect_error(unpaired_hand_vpc(d, lloq = LLOQ), "`lloq`.*simulated data")
})

test_that("a stratum of the simulated data that the observed data do not have is an error", {
  d <- unpaired_hand()
  d$od$ARM <- rep(c("a", "b"), 4)
  d$sd$ARM <- rep(c("a", "b", "c"), 8)
  expect_error(
    stratify(unpaired_hand_vpc(d), ~ARM),
    "`ARM` has the value c in the simulated data, which is not in the observed data"
  )
  d$sd$ARM <- rep(c("a", "b"), 12)
  vpc <- vpcstats(binning(stratify(unpaired_hand_vpc(d), ~ARM), bin = VISIT))
  expect_identical(nrow(vpc$stats), 12L)
  d$sd$ARM[5] <- NA
  expect_error(stratify(unpaired_hand_vpc(d), ~ARM), "missing values")
})

test_that("a numeric xbin vector is not accepted with unpaired rows", {
  d <- unpaired_hand()
  expect_error(
    binning(unpaired_hand_vpc(d), xbin = d$od$VISIT),
    "numeric `xbin` cannot be used with unpaired rows"
  )
})

test_that("refcorrect(), refcorrectCFB(), npde(), binless() and categorical VPCs stop for unpaired rows", {
  vpc <- unpaired_hand_vpc()
  expect_error(refcorrect(vpc), "refcorrect\\(\\) cannot be used with unpaired rows")
  expect_error(refcorrectCFB(vpc), "refcorrectCFB\\(\\) cannot be used with unpaired rows")
  expect_error(npde(vpc), "npde\\(\\) cannot be used with unpaired rows")
  expect_error(binless(vpc), "binless\\(\\) cannot be used with unpaired rows")
  expect_error(
    vpcstats(binning(vpc, bin = VISIT), vpc.type = "categorical"),
    "A categorical VPC cannot be used with unpaired rows"
  )
})

test_that("print() says that the simulated rows are unpaired", {
  vpc <- unpaired_hand_vpc()
  expect_output(print(vpc), "VPC with 3 replicates")
  expect_output(print(vpc), "Unpaired rows: 8 observed records and 24 simulated records")
  paired <- dropout_hand_vpc(flags = FALSE)
  expect_false(any(grepl("Unpaired", capture.output(print(paired)))))
})

test_that("the replicates of unpaired rows are counted and checked", {
  d <- unpaired_hand()
  one <- d$sd[d$sd$REP == 1, ]
  expect_error(
    simulated(observed(d$od, x = TIME, yobs = DV), one, ysim = DV, paired = FALSE, xsim = TIME, repl = REP),
    "only one replicate"
  )
  withr::local_options(pmxvpc.min_replicates_warning = TRUE)
  expect_warning(unpaired_hand_vpc(d), "only 3 replicates")
})

# Bundled example -------------------------------------------------------------------

test_that("the bundled unpaired data give a dropout VPC without flags", {
  sim <- pmxvpc::dropout_sim_unpaired
  expect_identical(length(unique(sim$REP)), 50L)
  # the records after dropout are absent: the replicates differ in size
  expect_gt(length(unique(table(sim$REP))), 1)
  expect_true(all(abs(sim$TSIM - sim$TIME) <= 24))
  obs <- pmxvpc::dropout_obs
  seen <- obs[obs$MISS == 0, ]
  vpc <- observed(seen, x = TIME / 168, yobs = CFB)
  vpc <- simulated(vpc, sim, ysim = CFB, paired = FALSE, xsim = TSIM / 168, repl = REP)
  vpc <- vpcstats(binning(vpc, bin = TIME / 168))
  # the observed percentiles are those of the paired dropout VPC
  paired <- simulated(observed(obs, x = TIME / 168, yobs = CFB), pmxvpc::dropout_sim, ysim = CFB)
  paired <- vpcstats(binning(dropout(paired, obs = MISS == 1, sim = MISS == 1), bin = TIME / 168))
  expect_equal(vpc$stats$y, paired$stats$y)
  expect_null(vpc$pctmiss)
  # the observed medians of the late bins are inside the simulated intervals
  late <- vpc$stats[vpc$stats$xbin >= 8 & vpc$stats$qname == "q0.5", ]
  expect_true(all(late$y >= late$lo & late$y <= late$hi))
})

test_that("observed records alone with flagged simulated records give the paired dropout VPC", {
  obs <- pmxvpc::dropout_obs
  sim <- pmxvpc::dropout_sim
  seen <- obs[obs$MISS == 0, names(obs) != "MISS"]
  vpc <- observed(seen, x = TIME / 168, yobs = CFB)
  vpc <- simulated(vpc, sim, ysim = CFB, paired = FALSE, xsim = TIME / 168, repl = REP)
  vpc <- vpcstats(binning(dropout(vpc, sim = MISS == 1), bin = TIME / 168))
  paired <- simulated(observed(obs, x = TIME / 168, yobs = CFB), sim, ysim = CFB)
  paired <- vpcstats(binning(dropout(paired, obs = MISS == 1, sim = MISS == 1), bin = TIME / 168))
  expect_equal(as.data.frame(vpc$stats), as.data.frame(paired$stats))
  expect_null(vpc$pctmiss)
  # without the flag, the simulated records after dropout are in the percentiles
  noflag <- observed(seen, x = TIME / 168, yobs = CFB)
  noflag <- simulated(noflag, sim, ysim = CFB, paired = FALSE, xsim = TIME / 168, repl = REP)
  noflag <- vpcstats(binning(noflag, bin = TIME / 168))
  expect_false(isTRUE(all.equal(noflag$stats$md, vpc$stats$md)))
})
