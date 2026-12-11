# dropout(): VPCs with dropout flags and paired rows. A flagged record is a
# planned observation after the dropout of the subject. Flagged values are
# left out of the percentiles, in the observed data and in each replicate.

testthat::local_edition(3)

q3 <- c(0.25, 0.5, 0.75)
qconf <- c(0.05, 0.5, 0.95)
# quantile type 7, the default of vpcstats()
q7 <- function(x, p) unname(quantile(x, p, type = 7))

# ---- Declaration -------------------------------------------------------------

test_that("dropout() stores a logical flag for every observed and simulated row", {
  d <- dropout_hand()
  vpc <- simulated(observed(d$od, x = TIME, yobs = DV), d$sd, ysim = DV)
  vpc <- dropout(vpc, obs = MISS == 1, sim = MISS == 1)
  expect_identical(vpc$obs$miss, d$od$MISS == 1)
  expect_identical(vpc$sim$miss, d$sd$MISS == 1)
})

test_that("dropout() stops for a flag that is not logical", {
  d <- dropout_hand()
  vpc <- simulated(observed(d$od, x = TIME, yobs = DV), d$sd, ysim = DV)
  expect_error(dropout(vpc, obs = MISS, sim = MISS == 1), "`obs` must be logical")
  expect_error(dropout(vpc, obs = MISS == 1, sim = MISS), "`sim` must be logical")
})

test_that("dropout() stops for a flag with missing values", {
  d <- dropout_hand()
  d$od$MISS[3] <- NA
  vpc <- simulated(observed(d$od, x = TIME, yobs = DV), d$sd, ysim = DV)
  expect_error(dropout(vpc, obs = MISS == 1, sim = MISS == 1), "`obs` has missing values")
  d <- dropout_hand()
  d$sd$MISS[20] <- NA
  vpc <- simulated(observed(d$od, x = TIME, yobs = DV), d$sd, ysim = DV)
  expect_error(dropout(vpc, obs = MISS == 1, sim = MISS == 1), "`sim` has missing values")
})

test_that("dropout() stops for a flag of the wrong length", {
  d <- dropout_hand()
  vpc <- simulated(observed(d$od, x = TIME, yobs = DV), d$sd, ysim = DV)
  expect_error(
    dropout(vpc, obs = c(TRUE, FALSE), sim = MISS == 1),
    "`obs` has length 2 but the observed data has 8 rows"
  )
  expect_error(
    dropout(vpc, obs = MISS == 1, sim = FALSE),
    "`sim` has length 1 but the simulated data has 24 rows"
  )
})

test_that("dropout() stops when it is called before simulated()", {
  d <- dropout_hand()
  vpc <- observed(d$od, x = TIME, yobs = DV)
  expect_error(dropout(vpc, obs = MISS == 1, sim = MISS == 1), "after simulated\\(\\)")
})

test_that("dropout() stops when one of the two flags is not given", {
  d <- dropout_hand()
  vpc <- simulated(observed(d$od, x = TIME, yobs = DV), d$sd, ysim = DV)
  expect_error(dropout(vpc, obs = MISS == 1), "`sim` must be given")
  expect_error(dropout(vpc, sim = MISS == 1), "`obs` must be given")
})

test_that("stratify() does not accept a variable named miss", {
  d <- dropout_hand()
  d$od$miss <- d$od$MISS
  vpc <- simulated(observed(d$od, x = TIME, yobs = DV), d$sd, ysim = DV)
  expect_error(stratify(vpc, ~miss), "must not include")
})

# ---- Statistics ----------------------------------------------------------------

test_that("flags that are all FALSE give the statistics of the pipeline without dropout()", {
  d <- sim_small(nid = 20, nrep = 6)
  base <- simulated(observed(d$od, x = TIME, yobs = DV, lloq = 60), d$sd, ysim = DV)
  rest <- function(o) vpcstats(predcorrect(binning(stratify(o, ~GRP), bin = TIME), pred = PRED))
  without <- suppressWarnings(rest(base))
  with <- suppressWarnings(rest(dropout(base, obs = rep(FALSE, nrow(d$od)), sim = rep(FALSE, nrow(d$sd)))))
  expect_identical(with$stats, without$stats)
  expect_identical(with$pctblq, without$pctblq)
  expect_true(all(with$pctmiss[, c("y", "lo", "md", "hi")] == 0))
  expect_null(without$pctmiss)
})

test_that("the percentiles are taken over the records that are not flagged", {
  vpc <- vpcstats(dropout_hand_vpc(), qpred = q3)
  st <- as.data.frame(vpc$stats)
  b1 <- st[st$bin == 1, ]
  b2 <- st[st$bin == 2, ]
  # bin 1: nothing flagged
  expect_equal(b1$y, q7(c(10, 20, 30, 40), q3))
  # bin 2, observed: 1, 2, 3; the placeholder 0 of the flagged record is not used
  expect_equal(b2$y, q7(c(1, 2, 3), q3))
  # bin 2, simulated: replicate 1 has 5, 6; replicate 3 has 2, 4, 6
  r1 <- q7(c(5, 6), q3)
  r3 <- q7(c(2, 4, 6), q3)
  for (i in 1:3) {
    expect_equal(c(b2$lo[i], b2$md[i], b2$hi[i]), q7(c(r1[i], r3[i]), qconf))
  }
})

test_that("a replicate with every record of a bin flagged is left out of the interval of that bin", {
  vpc <- vpcstats(dropout_hand_vpc(), qpred = q3)
  b2 <- as.data.frame(vpc$stats)[vpc$stats$bin == 2, ]
  # With replicate 2 (1, 3, 5, 7 if its flags were ignored) the median of the
  # medians would be 4; without it, it is the median of 5.5 and 4.
  expect_equal(b2$md[2], 4.75)
  expect_false(anyNA(b2[, c("lo", "md", "hi")]))
})

test_that("pctmiss is the percentage of flagged records out of all records of the bin", {
  vpc <- vpcstats(dropout_hand_vpc(), qpred = q3)
  pm <- as.data.frame(vpc$pctmiss)
  expect_identical(names(pm), c("bin", "xbin", "y", "lo", "md", "hi"))
  expect_equal(pm$y, c(0, 25))
  expect_equal(unlist(pm[1, c("lo", "md", "hi")], use.names = FALSE), c(0, 0, 0))
  expect_equal(unlist(pm[2, c("lo", "md", "hi")], use.names = FALSE), q7(c(50, 100, 25), qconf))
})

test_that("pctblq is taken over the records that are not flagged", {
  vpc <- vpcstats(dropout_hand_vpc(lloq = 2.5), qpred = q3)
  pb <- as.data.frame(vpc$pctblq)
  # bin 2, observed: 1 and 2 of 1, 2, 3 are below 2.5. The flagged record has
  # DV 0, below the limit, and is not counted (it would give 75%).
  expect_equal(pb$y, c(0, 100 * 2 / 3))
  # bin 2, simulated: 0 of 2 in replicate 1, no record in replicate 2, 1 of 3
  # in replicate 3
  expect_equal(unlist(pb[2, c("lo", "md", "hi")], use.names = FALSE), q7(c(0, 100 / 3), qconf))
})

test_that("a flagged observed record with a DV below the limit is not a BLQ value in the percentiles", {
  # Without flags the placeholder 0 enters bin 2 as a value below every other.
  with <- as.data.frame(vpcstats(dropout_hand_vpc(lloq = 0.5), qpred = q3)$stats)
  without <- as.data.frame(vpcstats(dropout_hand_vpc(flags = FALSE, lloq = 0.5), qpred = q3)$stats)
  expect_equal(with$y[with$bin == 2], q7(c(1, 2, 3), q3))
  expect_false(isTRUE(all.equal(with$y[with$bin == 2], without$y[without$bin == 2])))
})

test_that("the bins, their positions and the median PRED are taken from all rows of the design", {
  d <- dropout_small("some", nid = 30)
  # A flagged record keeps its x and its PRED; give the flagged records a
  # later time and a higher PRED, so that leaving them out would move the
  # bins, their positions and the median PRED.
  d$od[MISS == TRUE, `:=`(TIME = TIME + 0.4, PRED = PRED * 3)]
  d$od[is.na(DV), DV := 1]
  base <- simulated(observed(d$od, x = TIME, yobs = DV), d$sd, ysim = DV)
  rest <- function(o) predcorrect(binning(o, bin = "ntile", nbins = 3, xbin = "xmean"), pred = PRED)
  without <- rest(base)
  with <- rest(dropout(base, obs = MISS, sim = MISS))
  expect_identical(with$obs$bin, without$obs$bin)
  expect_identical(with$xbin, without$xbin)
  expect_identical(bininfo(with), bininfo(without))
  expect_identical(with$obs$ypc, without$obs$ypc)
  expect_identical(with$sim$ypc, without$sim$ypc)
  # the design without the flagged rows has other bin positions
  od2 <- d$od[MISS == FALSE]
  reduced <- binning(observed(od2, x = TIME, yobs = DV), bin = "ntile", nbins = 3, xbin = "xmean")
  expect_false(isTRUE(all.equal(reduced$xbin$xbin, with$xbin$xbin)))
})

test_that("with prediction correction the flagged values are left out as well", {
  d <- dropout_hand()
  d$od$PRED <- d$sd$PRED <- 10
  vpc <- simulated(observed(d$od, x = TIME, yobs = DV), d$sd, ysim = DV)
  vpc <- dropout(vpc, obs = MISS == 1, sim = MISS == 1)
  vpc <- vpcstats(predcorrect(binning(vpc, bin = TIME), pred = PRED), qpred = q3)
  # PRED is the same on every row, so the corrected values are the values
  b2 <- as.data.frame(vpc$stats)[vpc$stats$bin == 2, ]
  expect_equal(b2$y, q7(c(1, 2, 3), q3))
  expect_equal(b2$md[2], 4.75)
  expect_equal(vpc$pctmiss$y, c(0, 25))
})

test_that("a bin with every record after dropout gives no warning about censored values", {
  # The placeholder 0 of the flagged observed records is below the limit, but
  # a record after dropout is not a censored value.
  d <- dropout_hand()
  d$od$MISS[5:8] <- 1
  d$od$DV[5:8] <- 0
  d$sd$MISS[d$sd$TIME == 2] <- 1
  d$od$PRED <- d$sd$PRED <- 10
  vpc <- simulated(observed(d$od, x = TIME, yobs = DV, lloq = 0.5), d$sd, ysim = DV)
  vpc <- dropout(vpc, obs = MISS == 1, sim = MISS == 1)
  vpc <- predcorrect(binning(vpc, bin = TIME), pred = PRED)
  expect_warning(vpc <- vpcstats(vpc, qpred = q3), NA)
  expect_true(all(is.na(vpc$stats[bin == 2, c("y", "lo", "md", "hi")])))
})

test_that("a bin whose records before dropout are all censored gives the warning about censored values", {
  # Bin 2: the observed 1, 2 and 3 are below the limit of 4; the flagged
  # record has a placeholder above it.
  d <- dropout_hand()
  d$od$DV[8] <- 99
  d$od$PRED <- d$sd$PRED <- 10
  vpc <- simulated(observed(d$od, x = TIME, yobs = DV, lloq = 4), d$sd, ysim = DV)
  vpc <- dropout(vpc, obs = MISS == 1, sim = MISS == 1)
  vpc <- predcorrect(binning(vpc, bin = TIME), pred = PRED)
  expect_warning(vpcstats(vpc, qpred = q3), "Every observed value is censored in 1 bin")
})

# ---- Parts that do not take flags ---------------------------------------------

test_that("binless() stops when dropout flags are declared", {
  d <- dropout_small("some")
  vpc <- simulated(observed(d$od, x = TIME, yobs = DV), d$sd, ysim = DV)
  vpc <- dropout(vpc, obs = MISS, sim = MISS)
  expect_error(binless(vpc), "dropout flags")
})

test_that("dropout() stops for a binless VPC", {
  d <- dropout_small("none")
  vpc <- simulated(observed(d$od, x = TIME, yobs = DV), d$sd, ysim = DV)
  vpc <- binless(vpc, optimize = FALSE, lambda = c(1, 1, 1))
  expect_error(dropout(vpc, obs = MISS, sim = MISS), "binless")
})

test_that("categorical vpcstats() stops when dropout flags are declared", {
  d <- dropout_small("some")
  d$od[, CAT := as.integer(ID %% 3)]
  d$sd[, CAT := as.integer(ID %% 3)]
  vpc <- simulated(observed(d$od, x = TIME, yobs = CAT), d$sd, ysim = CAT)
  vpc <- binning(dropout(vpc, obs = MISS, sim = MISS), bin = TIME)
  expect_error(vpcstats(vpc, vpc.type = "categorical"), "dropout flags")
})

test_that("npde() stops when dropout flags are declared", {
  d <- dropout_small("some")
  vpc <- simulated(observed(d$od, x = TIME, yobs = DV), d$sd, ysim = DV)
  vpc <- dropout(vpc, obs = MISS, sim = MISS)
  expect_error(npde(vpc, id = ID), "dropout flags")
})

# ---- Extreme amounts of dropout ------------------------------------------------

dropout_edge_vpc <- function(obs, sim) {
  d <- dropout_small(obs, sim)
  vpc <- simulated(observed(d$od, x = TIME, yobs = DV), d$sd, ysim = DV)
  vpc <- dropout(vpc, obs = MISS, sim = MISS)
  vpcstats(binning(vpc, bin = TIME))
}

test_that("without any dropout pctmiss is 0 in every bin", {
  vpc <- expect_silent(dropout_edge_vpc("none", "none"))
  expect_true(all(vpc$pctmiss[, c("y", "lo", "md", "hi")] == 0))
  expect_false(anyNA(vpc$stats[, c("y", "lo", "md", "hi")]))
})

test_that("with nearly every subject gone the statistics are returned for every bin", {
  vpc <- expect_silent(dropout_edge_vpc("most", "most"))
  last <- vpc$pctmiss[bin == 8]
  expect_equal(last$y, 95)
  expect_equal(c(last$lo, last$md, last$hi), c(95, 95, 95))
  # one subject is left in the last bin: its value is every percentile
  expect_false(anyNA(vpc$stats[, c("y", "lo", "md", "hi")]))
})

test_that("with every subject gone before the last visit the last bin has missing statistics and pctmiss 100", {
  vpc <- expect_silent(dropout_edge_vpc("all", "all"))
  expect_true(all(is.na(vpc$stats[bin == 8, c("y", "lo", "md", "hi")])))
  expect_false(anyNA(vpc$stats[bin == 1, c("y", "lo", "md", "hi")]))
  last <- vpc$pctmiss[bin == 8]
  expect_equal(c(last$y, last$lo, last$md, last$hi), rep(100, 4))
})

test_that("dropout in the simulations only leaves the observed percentiles as they are", {
  vpc <- expect_silent(dropout_edge_vpc("none", "all"))
  expect_false(anyNA(vpc$stats$y))
  expect_true(all(is.na(vpc$stats[bin == 8, c("lo", "md", "hi")])))
  expect_true(all(vpc$pctmiss$y == 0))
  expect_equal(vpc$pctmiss[bin == 8]$md, 100)
})

test_that("dropout in the observed data only leaves the simulated intervals as they are", {
  vpc <- expect_silent(dropout_edge_vpc("all", "none"))
  expect_true(all(is.na(vpc$stats[bin == 8]$y)))
  expect_false(anyNA(vpc$stats[, c("lo", "md", "hi")]))
  expect_equal(vpc$pctmiss[bin == 8]$y, 100)
  expect_true(all(vpc$pctmiss[, c("lo", "md", "hi")] == 0))
})

# ---- Plot and print -------------------------------------------------------------

test_that("vpcplot() does not draw the observed records after dropout", {
  vpc <- vpcstats(dropout_hand_vpc(), qpred = q3)
  g <- vpcplot(vpc, show.points = TRUE)
  pts <- NULL
  for (l in g$layers) {
    if (inherits(l$geom, "GeomPoint") && !is.null(l$data$fct)) pts <- l$data
  }
  expect_equal(nrow(pts), 7)
  expect_false(0 %in% pts$y)
})

test_that("print() says that dropout flags are declared", {
  vpc <- dropout_hand_vpc()
  out <- paste(capture.output(print(vpc)), collapse = "\n")
  expect_match(out, "Dropout flags: 1 of 8 observed records and 7 of 24 simulated records")
  out0 <- paste(capture.output(print(dropout_hand_vpc(flags = FALSE))), collapse = "\n")
  expect_no_match(out0, "Dropout")
})

# ---- Bundled example -------------------------------------------------------------

test_that("on the bundled example the dropout VPC agrees with the data and the VPC without flags does not", {
  late <- c(8, 12, 16)
  outside <- function(vpc) {
    st <- vpc$stats[xbin %in% late]
    sum(st$y < st$lo | st$y > st$hi)
  }
  # With flags: the observed and the simulated percentiles are both taken
  # over the subjects who stayed.
  vpc <- observed(pmxvpc::dropout_obs, x = TIME / 168, yobs = CFB)
  vpc <- simulated(vpc, pmxvpc::dropout_sim, ysim = CFB)
  vpc <- dropout(vpc, obs = MISS == 1, sim = MISS == 1)
  vpc <- vpcstats(binning(vpc, bin = TIME / 168))
  expect_identical(outside(vpc), 0L)
  # Without flags: the observed records after dropout are removed, and the
  # simulations hold every subject.
  kept <- pmxvpc::dropout_obs$MISS == 0
  naive <- observed(pmxvpc::dropout_obs[kept, ], x = TIME / 168, yobs = CFB)
  naive <- simulated(naive, pmxvpc::dropout_sim[rep(kept, 50), ], ysim = CFB)
  naive <- vpcstats(binning(naive, bin = TIME / 168))
  expect_gt(outside(naive), 0L)
})
