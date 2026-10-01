testthat::local_edition(3)

# Phase 4 known bugs, input validation and rule fixes: PL5, PL6, AE7, AE9,
# AE10, BN1, BN2, BN3, BN5, BN7, BN8, BN9, PL8, PL9, RC1, RC5, RC6, RC7 and
# GitHub issue 11. Each test asserts the CORRECT behaviour; until the fix the
# expectation is wrapped in expect_known_bug().
#
# Not tested here: the user-declared category levels (BN5/PL8), whose API is
# designed in Phase 5.

# Bundled observed data (observations only) and the first `nrep` replicates of
# the bundled simulated data.
kv_obs <- function() {
  obs <- data.table::copy(pmxvpc::obs_data)[MDV == 0]
  obs$PRED <- pmxvpc::sim_data[MDV == 0 & REP == 1, PRED]
  obs
}

kv_sim <- function(nrep = 5) {
  data.table::copy(pmxvpc::sim_data)[MDV == 0 & REP <= nrep]
}

# Bundled categorical data, the first `nrep` replicates of the simulation.
kv_cat <- function(nrep = 20) {
  obs <- data.table::as.data.table(pmxvpc::obs_cat_data)
  sim <- data.table::as.data.table(pmxvpc::sim_cat_data)
  list(obs = obs, sim = sim[seq_len(nrep * nrow(obs))])
}

# Run `expr` and return its value, or the condition object if it errors, so
# that a failing expectation shows the error rather than hiding it.
kv_try <- function(expr) {
  tryCatch(expr, error = function(e) e)
}

# Expect `expr` to raise an error whose message matches `regexp`. Unlike
# testthat::expect_error() this is ONE expectation that fails (rather than
# re-throwing) when the error has some other message, so that it can sit inside
# expect_known_bug().
kv_expect_error <- function(expr, regexp) {
  cond <- tryCatch(
    {
      expr
      NULL
    },
    error = function(e) e
  )
  msg <- if (inherits(cond, "error")) {
    conditionMessage(cond)
  } else {
    "(no error was raised)"
  }
  testthat::expect_match(msg, regexp, perl = TRUE)
}

# Run `expr`, collecting the messages of the warnings it raises; the value is
# the condition object if `expr` errors. Returns list(value, warnings).
kv_warnings <- function(expr) {
  msgs <- character()
  value <- tryCatch(
    withCallingHandlers(expr, warning = function(w) {
      msgs <<- c(msgs, conditionMessage(w))
      invokeRestart("muffleWarning")
    }),
    error = function(e) e
  )
  list(value = value, warnings = msgs)
}

# ---- PL5: factor or character DV in a continuous VPC ------------------------

test_that("known bug PL5: a factor or character DV in a continuous VPC is an error", {
  obs <- kv_obs()
  sim <- kv_sim()
  obs[, DVF := factor(DV)]
  obs[, DVC := as.character(DV)]

  # Guards PL5: a factor DV is an error, not analysed through its integer
  # codes.
  kv_expect_error(
    observed(obs, x = TIME, yobs = DVF) %>%
      simulated(sim, ysim = DV) %>%
      binning(bin = NTIME) %>%
      vpcstats(),
    regexp = "factor"
  )
  # Guards PL5: a character DV is a clear error in observed(), not a
  # "non-numeric argument" error from vpcstats().
  kv_expect_error(
    observed(obs, x = TIME, yobs = DVC) %>%
      simulated(sim, ysim = DV) %>%
      binning(bin = NTIME) %>%
      vpcstats(),
    regexp = "character"
  )
})

test_that("a factor DV in a categorical VPC keeps working", {
  # Control for PL5: the check must not reject the categorical path.
  d <- kv_cat()
  d$obs[, zf := factor(zlencat)]
  vpc <- observed(d$obs, x = agemonths, yobs = zf) %>%
    simulated(d$sim, ysim = DV) %>%
    binning(bin = round(agemonths, 0))
  res <- suppressWarnings(vpcstats(vpc, vpc.type = "categorical"))
  expect_setequal(as.character(unique(res$stats$pname)), c("prop0", "prop1", "prop2"))
})

# ---- PL6: lengths in observed() and simulated() -----------------------------

test_that("known bug PL6: observed() rejects arguments of the wrong length", {
  obs <- kv_obs()
  expect_gt(nrow(obs), 5)

  # Guards PL6: a pred of the wrong length is an error, not recycled later
  # into a pcVPC.
  kv_expect_error(
    observed(obs, x = TIME, yobs = DV, pred = 1:5),
    regexp = "pred"
  )
  kv_expect_error(
    observed(obs, x = TIME[1:5], yobs = DV),
    regexp = "\\bx\\b"
  )
  kv_expect_error(
    observed(obs, x = TIME, yobs = DV[1:5]),
    regexp = "yobs"
  )
  kv_expect_error(
    observed(obs, x = TIME, yobs = DV, blq = DV < 5, lloq = rep(5, 5)),
    regexp = "lloq"
  )
  kv_expect_error(
    observed(obs, x = TIME, yobs = DV, alq = DV > 50, uloq = rep(50, 5)),
    regexp = "uloq"
  )
})

test_that("observed() accepts a scalar or a full-length lloq/uloq and pred", {
  # Controls for PL6: valid lengths keep working.
  obs <- kv_obs()
  o1 <- observed(obs, x = TIME, yobs = DV, pred = PRED, blq = DV < 5, lloq = 5)
  expect_equal(nrow(o1$obs), nrow(obs))
  o2 <- observed(obs, x = TIME, yobs = DV, blq = DV < 5, lloq = rep(5, nrow(obs)))
  expect_equal(nrow(o2$obs), nrow(obs))
})

test_that("known bug PL6: simulated() needs ysim and a whole number of replicates", {
  obs <- kv_obs()
  sim <- kv_sim()
  vpc <- observed(obs, x = TIME, yobs = DV)

  # Guards PL6: a missing ysim is named in the error.
  kv_expect_error(simulated(vpc, sim), regexp = "ysim")
  # Guards PL6: rows that are not a whole multiple of the observed rows are
  # an error, not silently recycled replicate numbers.
  kv_expect_error(
    suppressWarnings(simulated(vpc, sim[seq_len(nrow(obs) * 3 + 7)], ysim = DV)),
    regexp = "multiple|replicate"
  )
})

# ---- AE7 + PC10: NA in PRED under predcorrect() -----------------------------

ae7_vpc <- function(nrep = 20) {
  # Two bins (TIME 1 and TIME 10), three observations each; one NA PRED in
  # bin 1.
  obs <- data.table::data.table(
    TIME = rep(c(1, 10), each = 3),
    PRED = c(2, 4, NA, 10, 20, 40),
    DV = c(6, 6, 6, 10, 10, 10)
  )
  # Replicate r scales the observed DV by 1 + 0.01 * r.
  sim <- data.table::data.table(
    TIME = rep(obs$TIME, nrep),
    DV = rep(obs$DV, nrep) * (1 + 0.01 * rep(seq_len(nrep), each = nrow(obs)))
  )
  list(
    vpc = observed(obs, x = TIME, yobs = DV) %>%
      simulated(sim, ysim = DV) %>%
      binning(bin = TIME),
    obs = obs
  )
}

test_that("known bug AE7: predcorrect() takes the bin median PRED over the non-missing values", {
  d <- ae7_vpc()
  res <- kv_warnings(predcorrect(d$vpc, pred = PRED))
  expect_s3_class(res$value, "tidyvpcobj")

  # Bin 1 median over the non-missing PRED 2, 4 is 3; ypc = 3 / PRED * DV:
  # 3 / 2 * 6 = 9, 3 / 4 * 6 = 4.5, and NA for the record with PRED = NA.
  # Bin 2: median PRED 20, ypc = 20 / c(10, 20, 40) * 10 = 20, 10, 5.
  # Guards AE7: the bin median PRED ignores the NA record, so bin 1 is not
  # all NA.
  expect_equal(res$value$obs$ypc, c(9, 4.5, NA, 20, 10, 5))
  # The NA record is reported, with a count.
  expect_match(
    paste(res$warnings, collapse = " | "),
    "(missing|NA).*\\b1\\b|\\b1\\b.*(missing|NA)"
  )
})

test_that("known bug AE7: a bin with one NA PRED still has statistics", {
  d <- ae7_vpc()
  vpc <- suppressWarnings(predcorrect(d$vpc, pred = PRED))
  res <- suppressWarnings(vpcstats(vpc))
  stats <- res$stats[qname == "q0.5"]
  expect_equal(nrow(stats), 2)

  # Bin 1 observed median: median(9, 4.5) = 6.75 (the NA record is ignored).
  expect_equal(stats$y[1], 6.75)
  expect_false(anyNA(stats[1, .(lo, md, hi)]))
  # Bin 2 is untouched: median(20, 10, 5) = 10.
  expect_equal(stats$y[2], 10)
})

# ---- AE9 + PC8: binless() with NA or constant x -----------------------------

# A binless continuous chain on the bundled data; fixed lambda, so that no
# optimisation is involved.
ae9_chain <- function(obs, sim) {
  observed(obs, x = TIME, yobs = DV) %>%
    simulated(sim, ysim = DV) %>%
    binless(optimize = FALSE, lambda = c(2, 2, 2)) %>%
    vpcstats() %>%
    suppressWarnings()
}

test_that("known bug AE9: binless() names the problem when x or DV has NA, or x is constant", {
  sim <- kv_sim(nrep = 3)

  obs_na_x <- kv_obs()
  obs_na_x$TIME[3] <- NA
  # Before the fix: "args have differing numbers of rows".
  kv_expect_error(ae9_chain(obs_na_x, sim), regexp = "NA|missing")

  obs_na_y <- kv_obs()
  obs_na_y$DV[3] <- NA
  # Before the fix: "Supplied 549 items to be assigned to 550 items of column".
  kv_expect_error(ae9_chain(obs_na_y, sim), regexp = "NA|missing")

  obs_const <- kv_obs()
  obs_const$TIME <- 5
  sim_const <- data.table::copy(sim)
  sim_const$TIME <- 5
  # Before the fix: "invalid class 'matrix.csr' object: ra and ja don't have
  # equal lengths".
  kv_expect_error(ae9_chain(obs_const, sim_const), regexp = "constant|identical|all equal|same value")
})

# ---- AE10: number of replicates ---------------------------------------------

test_that("known bug AE10: simulated() errors with one replicate", {
  obs <- kv_obs()
  sim <- kv_sim(nrep = 1)
  expect_equal(nrow(sim), nrow(obs))
  kv_expect_error(
    observed(obs, x = TIME, yobs = DV) %>% simulated(sim, ysim = DV),
    regexp = "replicate"
  )
})

test_that("known bug AE10: simulated() warns with 2 to 19 replicates and not with 20", {
  # The suite switches the warning off (setup-options.R); turn it on here.
  withr::local_options(pmxvpc.min_replicates_warning = TRUE)
  obs <- kv_obs()
  vpc <- observed(obs, x = TIME, yobs = DV)
  expect_warning(simulated(vpc, kv_sim(nrep = 5), ysim = DV), regexp = "replicate")
  expect_warning(simulated(vpc, kv_sim(nrep = 19), ysim = DV), regexp = "replicate")
  # Control: 20 replicates are enough.
  expect_no_warning(simulated(vpc, kv_sim(nrep = 20), ysim = DV))
})

# ---- BN1: ntile binning never splits tied x ---------------------------------

bn1_vpc <- function(perm = NULL) {
  # 20 observations, 6 distinct x with 4, 4, 3, 3, 3, 3 ties; 20 replicates.
  set.seed(101)
  x <- rep(1:6, times = c(4, 4, 3, 3, 3, 3))
  obs <- data.table::data.table(x = x, DV = round(rexp(20, 0.2), 2))
  sim <- data.table::data.table(
    x = rep(x, 20),
    DV = round(rexp(20 * 20, 0.2), 2),
    REP = rep(1:20, each = 20)
  )
  if (!is.null(perm)) {
    # The same permutation of the rows within the observed data and within
    # every replicate.
    obs <- obs[perm]
    sim <- sim[rep(perm, 20) + rep(20 * (0:19), each = 20)]
  }
  observed(obs, x = x, yobs = DV) %>%
    simulated(sim, ysim = DV) %>%
    binning(bin = "ntile", nbins = 4)
}

test_that("known bug BN1: binning(bin = 'ntile') puts rows with the same x in the same bin", {
  vpc <- bn1_vpc()
  bins_per_x <- vpc$obs[, .(nbin = data.table::uniqueN(bin)), by = x]
  # Guards BN1: tied x values do not straddle a bin boundary.
  expect_equal(bins_per_x$nbin, rep(1L, 6))
})

test_that("known bug BN1: ntile statistics do not depend on the row order", {
  set.seed(7)
  perm <- sample(20)
  a <- suppressWarnings(vpcstats(bn1_vpc()))
  b <- suppressWarnings(vpcstats(bn1_vpc(perm)))
  expect_equal(a$stats, b$stats)
})

# ---- BN2: bins are (floor, ceiling], the first including its lower edge -----

# cut_at() returns character interval labels, which depend on the data (the
# edges are extended to min(x) and max(x)). The assignment is therefore
# compared as a partition: the index of each value's label in order of first
# appearance.
bn2_bins <- function(breaks, x) {
  lab <- pmxvpc::cut_at(breaks)(x)
  match(lab, unique(lab))
}

test_that("known bug BN2: a value on a break goes to the lower bin", {
  # Bins [1, 2], (2, 4], (4, 5]: 2 is in the first bin, 4 in the second.
  # Guards BN2: with breaks 2 and 4 the values are put in [1, 2], (2, 4],
  # (4, 5], not [1, 2) [2, 4) [4, 5].
  expect_equal(bn2_bins(c(2, 4), c(1, 2, 3, 4, 5)), c(1, 1, 2, 2, 3))
})

test_that("known bug BN2: the bin of a value on a break does not depend on the other values", {
  # Bins [2, 2], (2, 4]: 2 is in the first bin and 3 and 4 in the second.
  # Guards BN2: 4 stays in the upper bin even when no value exceeds it.
  expect_equal(bn2_bins(c(2, 4), c(2, 3, 4)), c(1, 2, 2))
  # The shared values 2, 3 and 4 are assigned alike with 1 and 5 added: 2 on
  # its own, 3 and 4 together.
  with_extra <- bn2_bins(c(2, 4), c(1, 2, 3, 4, 5))[2:4]
  expect_equal(
    match(with_extra, unique(with_extra)),
    bn2_bins(c(2, 4), c(2, 3, 4))
  )
})

# ---- BN3: NA in a stratification variable -----------------------------------

test_that("known bug BN3: NA in a stratification variable is a clear error", {
  obs <- kv_obs()
  obs$GENDER[c(1, 5)] <- NA
  sim <- kv_sim()
  # Guards BN3: the error names the NA in the stratification variable, not a
  # malformed data.table.
  kv_expect_error(
    suppressWarnings(
      observed(obs, x = TIME, yobs = DV) %>%
        simulated(sim, ysim = DV) %>%
        stratify(~GENDER)
    ),
    regexp = "(NA|missing).*GENDER|GENDER.*(NA|missing)"
  )
})

# ---- BN5 (+ PL8 data part): categories from observed and simulated together --

test_that("known bug BN5: a category only in the simulations appears in the statistics", {
  d <- kv_cat()
  d$obs[zlencat == 2, zlencat := 1]
  expect_false(2 %in% d$obs$zlencat)
  expect_true(2 %in% d$sim$DV)
  vpc <- observed(d$obs, x = agemonths, yobs = zlencat) %>%
    simulated(d$sim, ysim = DV) %>%
    binning(bin = round(agemonths, 0))
  res <- kv_try(suppressWarnings(vpcstats(vpc, vpc.type = "categorical")))
  expect_s3_class(res, "tidyvpcobj")
  # Guards BN5: prop2 of a category missing from the data is kept, not
  # dropped without a message.
  expect_true("prop2" %in% as.character(res$stats$pname))
  # The observed proportion of the missing category is 0 in every bin.
  expect_true({
    prop2 <- res$stats[pname == "prop2"]
    nrow(prop2) > 0 && all(prop2$y == 0)
  })
})

test_that("known bug BN5: a category absent from the simulations has proportion 0", {
  d <- kv_cat()
  d$sim[DV == 2, DV := 1]
  expect_true(2 %in% d$obs$zlencat)
  vpc <- observed(d$obs, x = agemonths, yobs = zlencat) %>%
    simulated(d$sim, ysim = DV) %>%
    binning(bin = round(agemonths, 0))
  # Guards BN5: a category with no observations in a stratum or bin does not
  # fail with a .SDcols error.
  res <- kv_try(suppressWarnings(vpcstats(vpc, vpc.type = "categorical")))
  expect_s3_class(res, "tidyvpcobj")
  prop2 <- if (inherits(res, "tidyvpcobj")) res$stats[pname == "prop2"] else NULL
  expect_true(!is.null(prop2) && nrow(prop2) > 0 && all(prop2[, c(lo, md, hi)] == 0))
})

# ---- PL8 / PL9: categorical vpcplot -----------------------------------------

cat_vpc <- function(...) {
  d <- kv_cat()
  observed(d$obs, x = agemonths, yobs = zlencat) %>%
    simulated(d$sim, ysim = DV) %>%
    binning(bin = round(agemonths, 0)) %>%
    vpcstats(vpc.type = "categorical")
}

test_that("known bug PL8: cat.levels without cat.labels plots, with labels defaulting to the levels", {
  vc <- cat_vpc()
  # Guards PL8: cat.levels alone plots, with labels defaulting to the levels.
  p <- kv_try(suppressWarnings(vpcplot(vc, cat.levels = c(0, 1))))
  expect_s3_class(p, "ggplot")
  built <- if (inherits(p, "ggplot")) kv_try(ggplot2::ggplot_build(p)) else p
  expect_s3_class(built, "ggplot_built")
})

test_that("known bug PL8: selecting a subset of the levels does not warn", {
  vc <- cat_vpc()
  # Guards PL8: a subset of the levels is not a warning.
  expect_no_warning(vpcplot(vc, cat.levels = c(0, 1), cat.labels = c("a", "b")))
})

test_that("a categorical vpcplot with all levels and labels works without a warning", {
  # Control for PL8.
  vc <- cat_vpc()
  expect_no_warning(
    p <- vpcplot(vc, cat.levels = c(0, 1, 2), cat.labels = c("a", "b", "c"))
  )
  expect_s3_class(ggplot2::ggplot_build(p), "ggplot_built")
})

test_that("known bug PL9: a categorical vpcplot with 7 categories builds", {
  d <- kv_cat()
  set.seed(2)
  d$obs[, z7 := sample(0:6, .N, TRUE)]
  d$sim[, D7 := sample(0:6, .N, TRUE)]
  v7 <- observed(d$obs, x = agemonths, yobs = z7) %>%
    simulated(d$sim, ysim = D7) %>%
    binning(bin = round(agemonths, 0)) %>%
    vpcstats(vpc.type = "categorical")
  expect_equal(nlevels(v7$stats$pname), 7)

  # Guards PL9: seven categories get enough colours to build the plot.
  built <- kv_try(ggplot2::ggplot_build(vpcplot(v7)))
  expect_s3_class(built, "ggplot_built")
})

# ---- BN7, BN8, BN9: binning() arguments and order ----------------------------

test_that("known bug BN7: a stratum level that does not exist is an error", {
  vpc <- observed(kv_obs(), x = TIME, yobs = DV) %>%
    simulated(kv_sim(), ysim = DV) %>%
    stratify(~GENDER)
  # Guards BN7: a stratum level that does not exist is an error, not a
  # silent return with no bin assigned.
  kv_expect_error(
    binning(vpc, stratum = list(GENDER = "X"), bin = "ntile", nbins = 3),
    regexp = "stratum|level|GENDER"
  )
})

test_that("binning() with an existing stratum level works", {
  # Control for BN7.
  vpc <- observed(kv_obs(), x = TIME, yobs = DV) %>%
    simulated(kv_sim(), ysim = DV) %>%
    stratify(~GENDER)
  levels_present <- unique(vpc$obs$GENDER)
  res <- binning(vpc, stratum = list(GENDER = levels_present[1]), bin = "ntile", nbins = 3)
  expect_equal(sum(!is.na(res$obs$bin)), sum(vpc$obs$GENDER == levels_present[1]))
})

test_that("known bug BN8: invalid nbins and xbin are errors at binning() time", {
  vpc <- observed(kv_obs(), x = TIME, yobs = DV) %>%
    simulated(kv_sim(), ysim = DV)
  # Guards BN8: nbins below 2 (as in PsN; 0 and 1) and non-integer nbins are
  # errors.
  kv_expect_error(binning(vpc, bin = "ntile", nbins = 0), regexp = "nbins")
  kv_expect_error(binning(vpc, bin = "ntile", nbins = 1), regexp = "at least 2")
  kv_expect_error(binning(vpc, bin = "pam", nbins = 1), regexp = "at least 2")
  kv_expect_error(binning(vpc, bin = "ntile", nbins = 2.5), regexp = "nbins")
  # Guards BN8: "median" (a typo of "xmedian") is caught in binning(), not
  # only in vpcstats().
  kv_expect_error(binning(vpc, bin = "ntile", nbins = 4, xbin = "median"), regexp = "xbin")
})

test_that("known bug BN9: stratify() after binning() is a clear error", {
  vpc <- observed(kv_obs(), x = TIME, yobs = DV) %>%
    simulated(kv_sim(), ysim = DV) %>%
    binning(bin = NTIME)
  # Guards BN9: stratify() after binning() is an error at once, not a
  # "some columns are not in the data.table" error from vpcstats().
  kv_expect_error(stratify(vpc, ~GENDER), regexp = "stratify\\(\\).*before.*binning\\(\\)")
})

# ---- RC1: npde() simulated npd and npde match their own observation ----------

test_that("known bug RC1: simulated npd and npde are ranks within the same observation", {
  # One individual, 2 observations (TIME 1, 2), 4 replicates stacked in
  # replicate order. Simulated values:
  #   TIME 1: 1, 2, 3, 4 for replicates 1..4  -> ranks 1, 2, 3, 4
  #   TIME 2: 40, 10, 30, 20                  -> ranks 4, 1, 3, 2
  # pd.sim = rank / (K + 1) with K = 4 replicates, in the row order of the
  # simulated data (replicate 1: TIME 1, TIME 2; replicate 2: ...):
  #   ranks 1, 4, 2, 1, 3, 3, 4, 2
  obs <- data.table::data.table(ID = 1, TIME = 1:2, DV = c(100, 200))
  sim <- data.table::data.table(
    ID = 1, TIME = rep(1:2, 4), REP = rep(1:4, each = 2),
    DV = c(1, 40, 2, 10, 3, 30, 4, 20)
  )
  # (npde() gives no warning here.)
  res <-
    observed(obs, x = NULL, y = DV) %>%
    simulated(sim, y = DV) %>%
    npde(id = ID)


  # Guards RC1 (with B1): the simulated npd are qnorm(c(1, 4, 2, 1, 3, 3, 4,
  # 2) / 5), the ranks across replicates of each observation laid out
  # replicate by replicate; ranks laid out observation by observation, as
  # qnorm(c(1, 2, 3, 4, 4, 1, 3, 2) / 5), are wrong. B1 is tested above.
  expect_equal(res$npdesim$npd, qnorm(c(1, 4, 2, 1, 3, 3, 4, 2) / 5))

  # npde: the same ranking after decorrelation. Computed independently here:
  # epred = mean of the replicates per observation, L = t(chol(cov)) (lower
  # triangular, cov = L %*% t(L)), eswres = L^-1 (ysim - epred) by forward
  # substitution; rank each observation's row across replicates.
  ysim <- matrix(sim$DV, nrow = 2) # observations x replicates
  epred <- rowMeans(ysim)
  eswres <- forwardsolve(t(chol(cov(t(ysim)))), ysim - epred)
  # The decorrelated residuals have the identity as their covariance.
  expect_equal(cov(t(eswres)), diag(2))
  ranks <- t(apply(eswres, 1, rank)) # observations x replicates
  expect_equal(res$npdesim$npde, qnorm(as.vector(ranks) / 5))
})

# ---- rcVPC: RC5, RC6, RC7 and GitHub issue 11 --------------------------------

# Synthetic data as in test-regress-rcvpc.R. REF is the observation index
# within a replicate.
rc_data <- function(log_scale = FALSE, n_id = 8, times = c(1, 2, 4, 8),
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
  # PRED of the independent variable (used by IDV_refcorr = TRUE)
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

rc_refcorrect <- function(d, idv = FALSE) {
  vpc <- observed(d$obs, x = TIME, yobs = DV) %>%
    simulated(d$sim, ysim = DV)
  if (idv) {
    refcorrect(
      vpc,
      refdata = d$ref, yref = DV, xref = TIME, ypred = PRED,
      PRED_simdata = d$pred_sim, PRED_refdata = d$pred_ref,
      IDV_refcorr = TRUE
    )
  } else {
    refcorrect(vpc, refdata = d$ref, yref = DV, xref = TIME, ypred = PRED)
  }
}

rc_refcorrect_cfb <- function(d) {
  observed(d$obs, x = TIME, yobs = DV) %>%
    simulated(d$sim, ysim = DV) %>%
    refcorrectCFB(
      refdata = d$ref, yref = DV, xref = TIME,
      PRED_simdata = d$pred_sim, PRED_refdata = d$pred_ref, lb = -1
    )
}

test_that("known bug RC5: refcorrect() warns, with a count, about values <= 0 on the normal scale", {
  d <- rc_data()
  # Two simulated values <= 0, at different REF: -0.2 and exactly 0.
  d$sim$DV[d$sim$REP == 3 & d$sim$REF == 5] <- -0.2
  d$sim$DV[d$sim$REP == 2 & d$sim$REF == 6] <- 0
  res <- kv_warnings(rc_refcorrect(d))
  expect_s3_class(res$value, "tidyvpcobj")
  # Set aside the tidyselect deprecation warning that sdX() raises.
  msgs <- grep("tidyselect", res$warnings, value = TRUE, invert = TRUE)

  # The NA behaviour is kept: the observation of an affected REF is NA.
  expect_true(all(is.na(res$value$obs$ypc[c(5, 6)])))
  # Guards RC5: a warning gives the number of affected records.
  expect_match(paste(msgs, collapse = " | "), "\\b2\\b")
})

test_that("known bug RC6: a reference IDV prediction of 0 does not give NaN x", {
  d <- rc_data()
  d$pred_ref$TIME[d$pred_ref$REF == 5] <- 0
  o <- suppressWarnings(rc_refcorrect(d, idv = TRUE))
  # Guards RC6: no NaN x.
  expect_false(any(is.nan(o$obs$x)))
  expect_false(any(is.nan(o$sim$x)))
})

test_that("known bug RC7: REP numbered 2..n+1 works or the error mentions REP", {
  d <- rc_data()
  for (nm in c("sim", "ref", "pred_sim", "pred_ref")) {
    d[[nm]]$REP <- d[[nm]]$REP + 1
  }
  ok_or_mentions_rep <- function(res) {
    !inherits(res, "error") || grepl("REP", conditionMessage(res))
  }
  # Guards RC7: either it works or the error mentions REP.
  expect_true(ok_or_mentions_rep(kv_try(suppressWarnings(rc_refcorrect(d)))))
  expect_true(ok_or_mentions_rep(kv_try(suppressWarnings(rc_refcorrect(d, idv = TRUE)))))
  expect_true(ok_or_mentions_rep(kv_try(suppressWarnings(rc_refcorrect_cfb(d)))))
})

test_that("known bug GitHub issue 11: refcorrect() and refcorrectCFB() name a missing REF column", {
  # Matches an error that names the data set and the REF column (GitHub
  # issue 11), not the unrelated "object 'REF' not found" from dplyr.
  names_ref <- "(?=.*REF)(?=.*(simdata|refdata))"

  d <- rc_data()
  d$sim$REF <- NULL
  kv_expect_error(suppressWarnings(rc_refcorrect(d)), regexp = names_ref)
  d <- rc_data()
  d$ref$REF <- NULL
  kv_expect_error(suppressWarnings(rc_refcorrect(d)), regexp = names_ref)
  d <- rc_data()
  d$sim$REF <- NULL
  kv_expect_error(suppressWarnings(rc_refcorrect_cfb(d)), regexp = names_ref)
  d <- rc_data()
  d$ref$REF <- NULL
  kv_expect_error(suppressWarnings(rc_refcorrect_cfb(d)), regexp = names_ref)
})

test_that("refcorrect() and refcorrectCFB() run on complete synthetic data", {
  # Control for the rcVPC tests above.
  d <- rc_data()
  expect_s3_class(suppressWarnings(rc_refcorrect(d)), "tidyvpcobj")
  expect_s3_class(suppressWarnings(rc_refcorrect(d, idv = TRUE)), "tidyvpcobj")
  expect_s3_class(suppressWarnings(rc_refcorrect_cfb(d)), "tidyvpcobj")
})

# ---- BN5: declared categories (the `levels` argument) ------------------------

test_that("vpcstats(levels =) fixes the set and order of the categories", {
  d <- kv_cat()
  vpc <- observed(d$obs, x = agemonths, yobs = zlencat) %>%
    simulated(d$sim, ysim = DV) %>%
    binning(bin = round(agemonths, 0))

  res <- vpcstats(vpc, vpc.type = "categorical", levels = c(2, 0, 1))
  expect_equal(levels(res$stats$pname), c("prop2", "prop0", "prop1"))

  # A declared category that never occurs has proportion 0 throughout.
  res <- vpcstats(vpc, vpc.type = "categorical", levels = c(0, 1, 2, 3))
  prop3 <- res$stats[pname == "prop3"]
  expect_true(nrow(prop3) > 0 && all(prop3[, c(y, lo, md, hi)] == 0))

  # Data values outside the declared categories are an error.
  expect_error(
    vpcstats(vpc, vpc.type = "categorical", levels = c(0, 1)),
    "not among the declared `levels`"
  )
})
