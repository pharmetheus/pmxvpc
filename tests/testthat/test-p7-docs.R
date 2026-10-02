# Tests added by the Phase 7 tests-and-documentation review: behaviours that
# existing tests named or implied but did not check.

p7_quiet <- function(env = parent.frame()) {
  rlang::local_options(lifecycle_verbosity = "quiet", .frame = env)
}

# ---- Categorical VPC with a declared limit -----------------------------------

test_that("a categorical VPC with a declared limit is an error, as with a flagged record", {
  d <- list(
    obs = as.data.table(pmxvpc::obs_cat_data),
    sim = as.data.table(pmxvpc::sim_cat_data)
  )
  d$sim <- d$sim[seq_len(5 * nrow(d$obs))]
  base <- observed(d$obs, x = agemonths, yobs = zlencat) %>%
    simulated(d$sim, ysim = DV) %>%
    binning(bin = round(agemonths, 0))

  # control: a flagged record
  flagged <- censoring(base, blq = rep(c(TRUE, FALSE), length.out = nrow(d$obs)), lloq = -1)
  expect_error(
    vpcstats(flagged, vpc.type = "categorical"),
    "Censoring not supported for categorical vpc"
  )
  # a limit that is declared but flags nothing
  declared <- censoring(base, blq = rep(FALSE, nrow(d$obs)), lloq = -100)
  expect_error(
    vpcstats(declared, vpc.type = "categorical"),
    "Censoring not supported for categorical vpc"
  )
  declared_u <- censoring(base, uloq = 100)
  expect_error(
    vpcstats(declared_u, vpc.type = "categorical"),
    "Censoring not supported for categorical vpc"
  )
  # no limit declared: fine
  expect_no_error(vpcstats(base, vpc.type = "categorical"))
})

# ---- npde(): observed side, by hand ------------------------------------------

# Small data: 4 individuals, 3 records each, in time order, with a random
# effect per individual (so the records of an ID are correlated) and `nrep`
# replicates. `obs$DV` is the observed value.
npde_data <- function(nrep = 200, seed = 11) {
  set.seed(seed)
  obs <- data.table::CJ(ID = 1:4, TIME = c(1, 2, 3))
  mk <- function() {
    eta <- rnorm(4, 0, 1)
    10 - 2 * obs$TIME + eta[obs$ID] + rnorm(nrow(obs), 0, 0.5)
  }
  obs[, DV := mk()]
  sim <- data.table::rbindlist(lapply(seq_len(nrep), function(r) {
    d <- data.table::copy(obs)
    d[, REP := r]
    d[, DV := mk()]
    d
  }))
  list(obs = obs, sim = sim, nrep = nrep)
}

# The quantities of one individual, from its observed vector `y` and its
# nobs x nrep matrix of simulated values `ys`, written out from the
# definitions (decorrelation as in the npde package: t(solve(chol(V))) applied
# to y - E, V the covariance across replicates). `u` is the jitter of a
# smooth = TRUE run (NULL otherwise).
hand_npde <- function(y, ys, u = NULL) {
  nrep <- ncol(ys)
  E <- rowMeans(ys)
  V <- cov(t(ys))
  L <- t(chol(V)) # V = L %*% t(L)
  dec <- function(r) solve(L, r)
  ewres <- drop(dec(y - E))
  ews <- dec(ys - E)
  pd <- rowMeans(ys < y)
  pde <- rowMeans(ews < ewres)
  fix <- function(p) {
    if (is.null(u)) {
      p[p == 0] <- 1 / (2 * nrep)
      p[p == 1] <- 1 - 1 / (2 * nrep)
      p
    } else {
      p[p == 1] <- 1 - 1 / nrep
      p + u
    }
  }
  list(
    epred = E, eres = y - E, ewres = ewres, ews = ews,
    npd = qnorm(fix(pd)), npde = qnorm(fix(pde))
  )
}

npde_by_hand <- function(d, u_by_id = NULL) {
  res <- lapply(1:4, function(i) {
    rows <- which(d$obs$ID == i)
    ys <- matrix(d$sim$DV, nrow = nrow(d$obs))[rows, , drop = FALSE]
    hand_npde(d$obs$DV[rows], ys, u = u_by_id[[i]])
  })
  res
}

npde_run <- function(d, ...) {
  base <- observed(d$obs, x = TIME, yobs = DV) %>%
    simulated(d$sim, ysim = DV)
  npde(base, id = ID, ...)
}

test_that("npde() observed side: epred, eres, ewres, npd, npde equal a hand calculation", {
  p7_quiet()
  d <- npde_data()
  # one observed value beyond every simulated value (pd and pde = 1) and one
  # below all of them (pd and pde = 0), for the extreme-value rule
  d$obs[ID == 1 & TIME == 1, DV := 1000]
  d$obs[ID == 2 & TIME == 1, DV := -1000]
  res <- npde_run(d)
  h <- npde_by_hand(d)
  ob <- res$npdeobs
  expect_equal(ob$iter, rep(0L, 12))
  for (i in 1:4) {
    rows <- which(d$obs$ID == i)
    expect_equal(ob$epred[rows], h[[i]]$epred, tolerance = 1e-10)
    expect_equal(ob$eres[rows], h[[i]]$eres, tolerance = 1e-10)
    expect_equal(ob$ewres[rows], h[[i]]$ewres, tolerance = 1e-10)
    expect_equal(ob$npd[rows], h[[i]]$npd, tolerance = 1e-10)
    expect_equal(ob$npde[rows], h[[i]]$npde, tolerance = 1e-10)
  }
  # the extreme-value rule: finite, and equal to the bound
  nrep <- d$nrep
  expect_equal(ob$npde[1], qnorm(1 - 1 / (2 * nrep)))
  expect_equal(ob$npd[1], qnorm(1 - 1 / (2 * nrep)))
  expect_equal(ob$npde[4], qnorm(1 / (2 * nrep)))
  expect_true(all(is.finite(ob$npde)))
  # and the signs: a large observed value has a positive eres
  expect_gt(ob$eres[1], 0)
  expect_lt(ob$eres[4], 0)
})

test_that("npde() decorrelated simulated residuals have the identity as covariance", {
  p7_quiet()
  d <- npde_data()
  res <- npde_run(d)
  h <- npde_by_hand(d)
  sm <- res$npdesim
  for (i in 1:4) {
    rows <- which(d$obs$ID == i)
    # simulated rows: replicate-major, as supplied
    ew <- vapply(seq_len(d$nrep), function(r) {
      sm[iter == r]$ewres[rows]
    }, numeric(length(rows)))
    expect_equal(cov(t(ew)), diag(length(rows)), tolerance = 1e-8)
    expect_equal(unname(ew), unname(h[[i]]$ews), tolerance = 1e-10)
  }
})

test_that("npde(smooth = TRUE) adds the uniform jitter on [0, 1/nrep) and is reproducible", {
  p7_quiet()
  d <- npde_data()
  d$obs[ID == 1 & TIME == 1, DV := 1000]
  set.seed(5)
  res <- npde_run(d, smooth = TRUE)
  # the same draws by hand: one runif(nobs, 0, 1/nrep) per ID, in order of ID
  set.seed(5)
  us <- lapply(1:4, function(i) runif(3, 0, 1 / d$nrep))
  h <- npde_by_hand(d, u_by_id = us)
  ob <- res$npdeobs
  for (i in 1:4) {
    rows <- which(d$obs$ID == i)
    expect_equal(ob$npd[rows], h[[i]]$npd, tolerance = 1e-10)
    expect_equal(ob$npde[rows], h[[i]]$npde, tolerance = 1e-10)
  }
  expect_true(all(is.finite(ob$npde)))
  set.seed(5)
  expect_identical(npde_run(d, smooth = TRUE)$npdeobs, res$npdeobs)
})

# ---- refcorrect(IDV_refcorr = TRUE): the corrected x, by hand ----------------

# 8 individuals x 4 records, 6 replicates; the simulated and reference times
# vary between replicates (a corrected x needs that), the PRED data sets hold
# the predicted times.
rcx_data <- function(times = c(1, 2, 4, 8), n_id = 8, nrep = 6) {
  set.seed(20260601)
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
  pred_sim$TIME <- sdata$TIME * 0.95 * exp(rnorm(n * nrep, 0, 0.05))
  pred_ref <- refdata
  pred_ref$TIME <- refdata$TIME * 1.1 * exp(rnorm(n * nrep, 0, 0.2))
  list(obs = obs, sim = sdata, ref = refdata, pred_sim = pred_sim, pred_ref = pred_ref)
}

# The corrected x written out: the observed or simulated x is multiplied by
# the ratio of the reference to the simulated predicted x, then its log is
# rescaled by the ratio of the standard deviations (across replicates, by REF)
# of the reference x and of the corrected simulated x, around the log of the
# reference predicted x.
rcx_by_hand <- function(d) {
  lg <- function(x) ifelse(x < 1e-5, log(1e-4), log(x)) # as the package
  n <- nrow(d$obs)
  ratio <- ifelse(d$pred_ref$TIME < 1e-6 | d$pred_sim$TIME < 1e-6,
    1, d$pred_ref$TIME / d$pred_sim$TIME
  )
  lnrpc <- lg(d$sim$TIME * ratio)
  lnref <- lg(d$ref$TIME)
  sd_ref <- ave(lnref, d$sim$REF, FUN = sd)
  sd_rpc <- ave(lnrpc, d$sim$REF, FUN = sd)
  centre <- lg(d$pred_ref$TIME)
  sim_x <- exp(centre + (lnrpc - centre) * sd_ref / sd_rpc)
  first <- d$sim$REP == 1
  obs_lnrpc <- lg(d$obs$TIME * ratio[first])
  obs_x <- exp(centre[first] + (obs_lnrpc - centre[first]) * sd_ref[first] / sd_rpc[first])
  list(sim = sim_x, obs = obs_x, sd_ratio = sd_ref / sd_rpc)
}

test_that("refcorrect() and refcorrectCFB() with IDV_refcorr = TRUE set x to the corrected values", {
  p7_quiet()
  d <- rcx_data()
  h <- rcx_by_hand(d)
  vpc <- observed(d$obs, x = TIME, yobs = DV) %>%
    simulated(d$sim, ysim = DV)
  o1 <- refcorrect(
    vpc,
    refdata = d$ref, yref = DV, xref = TIME, ypred = PRED,
    PRED_simdata = d$pred_sim, PRED_refdata = d$pred_ref, IDV_refcorr = TRUE
  )
  o2 <- refcorrectCFB(
    vpc,
    refdata = d$ref, yref = DV, xref = TIME,
    PRED_simdata = d$pred_sim, PRED_refdata = d$pred_ref, lb = -1,
    IDV_refcorr = TRUE
  )
  # the data must make the variability step do something: with the
  # standard-deviation ratio at 1 the check could not tell it from its inverse
  expect_gt(min(abs(h$sd_ratio - 1)), 0.01)
  for (o in list(o1, o2)) {
    expect_equal(o$sim$x, h$sim, tolerance = 1e-10)
    expect_equal(o$obs$x, h$obs, tolerance = 1e-10)
    # and they are not the uncorrected times
    expect_gt(max(abs(o$sim$x - d$sim$TIME)), 0.1)
  }
})

# ---- Binned VPC: a limit that varies by record, for simulated censoring ------

# 10 records, two bins of 5. The simulated value of a record is the same in
# every replicate (the observed y + 0.5), so what is censored depends on the
# record's own limit only.
lq_data <- function(nrep = 3) {
  obs <- data.table::data.table(
    ID = 1:10, X = 1:10, DV = as.numeric(1:10), PRED = 1,
    BIN = rep(1:2, each = 5),
    LLOQ = c(2, 5, 2, 5, 2, 9, 9, 9, 2, 2)
  )
  sim <- data.table::rbindlist(lapply(seq_len(nrep), function(r) {
    d <- data.table::copy(obs)
    d[, REP := r]
    d[, DV := DV + 0.5]
    d
  }))
  list(obs = obs, sim = sim)
}

test_that("binned VPC: simulated values are censored against the limit of their own record (percent BLQ)", {
  p7_quiet()
  d <- lq_data()
  v <- observed(d$obs, x = X, yobs = DV) %>%
    simulated(d$sim, ysim = DV) %>%
    censoring(blq = DV < LLOQ, lloq = LLOQ) %>%
    binning(bin = BIN) %>%
    vpcstats()
  # by hand: sim y = DV + 0.5 is below the record's limit in records
  # 1, 2, 4 (bin 1: 3 of 5) and 6, 7, 8 (bin 2: 3 of 5)
  simflag <- (d$obs$DV + 0.5) < d$obs$LLOQ
  expect_equal(
    simflag,
    c(TRUE, TRUE, FALSE, TRUE, FALSE, TRUE, TRUE, TRUE, FALSE, FALSE)
  )
  hand <- as.numeric(tapply(simflag, d$obs$BIN, mean)) * 100
  pb <- v$pctblq[order(xbin)]
  expect_equal(pb$md, hand)
  expect_equal(pb$lo, hand)
  expect_equal(pb$hi, hand)
  # observed side, for reference
  obsflag <- d$obs$DV < d$obs$LLOQ
  expect_equal(pb$y, as.numeric(tapply(obsflag, d$obs$BIN, mean)) * 100)
})

test_that("binned VPC: simulated values are censored against the limit of their own record (pcVPC)", {
  p7_quiet()
  d <- lq_data()
  v <- observed(d$obs, x = X, yobs = DV, pred = PRED) %>%
    simulated(d$sim, ysim = DV) %>%
    censoring(blq = DV < LLOQ, lloq = LLOQ) %>%
    binning(bin = BIN) %>%
    predcorrect(pred = PRED) %>%
    vpcstats()
  # With prediction correction the censored simulated values are removed; the
  # median of the others is the simulated median (PRED is 1, so the
  # correction is the identity)
  keep <- !((d$obs$DV + 0.5) < d$obs$LLOQ)
  hand <- vapply(1:2, function(b) {
    i <- d$obs$BIN == b & keep
    median((d$obs$DV + 0.5)[i])
  }, numeric(1))
  expect_equal(hand, c(4.5, 10)) # bin 1: 3.5, 5.5; bin 2: 9.5, 10.5
  st <- v$stats[qname == "q0.5"][order(xbin)]
  expect_equal(st$md, hand)
})

# ---- Unknown named arguments are an error in every function with `...` -------

test_that("every exported function with `...` rejects an unknown named argument", {
  p7_quiet()
  d <- rcx_data()
  d$obs$GRP <- rep(c("A", "B"), length.out = nrow(d$obs))
  base <- observed(d$obs, x = TIME, yobs = DV, pred = PRED) %>%
    simulated(d$sim, ysim = DV)
  binned <- binning(base, bin = "eqcut", nbins = 3)
  stats <- vpcstats(binned)
  refc <- function(...) {
    refcorrect(base,
      refdata = d$ref, yref = DV, xref = TIME, ypred = PRED, ...
    )
  }
  refcfb <- function(...) {
    refcorrectCFB(base,
      refdata = d$ref, yref = DV, xref = TIME,
      PRED_simdata = d$pred_sim, PRED_refdata = d$pred_ref, lb = -1, ...
    )
  }

  # Each entry runs the function with the extra arguments given in `...`.
  calls <- list(
    observed = function(...) observed(d$obs, x = TIME, yobs = DV, ...),
    simulated = function(...) {
      simulated(observed(d$obs, x = TIME, yobs = DV), d$sim, ysim = DV, ...)
    },
    censoring = function(...) censoring(base, blq = DV < 5, lloq = 5, ...),
    stratify = function(...) stratify(base, ~GRP, ...),
    binning = function(...) binning(base, bin = "eqcut", nbins = 3, ...),
    binless = function(...) binless(base, optimize = FALSE, lambda = c(2, 2, 2), ...),
    predcorrect = function(...) predcorrect(base, pred = PRED, ...),
    nopredcorrect = function(...) nopredcorrect(predcorrect(base, pred = PRED), ...),
    vpcstats = function(...) vpcstats(binned, ...),
    bininfo = function(...) bininfo(binned, ...),
    refcorrect = refc,
    refcorrectCFB = refcfb,
    norefcorrect = function(...) norefcorrect(refc(), ...),
    norefcorrectCFB = function(...) norefcorrectCFB(refcfb(), ...),
    npde = function(...) npde(base, id = ID, ...),
    vpcplot = function(...) vpcplot(stats, ...)
  )
  expect_length(calls, 16)

  for (nm in names(calls)) {
    # control: the call itself is valid, so the error below is the argument's
    expect_no_error(calls[[nm]]())
    err <- tryCatch(calls[[nm]](foo = 1), error = function(e) e)
    expect_true(inherits(err, "error"), info = paste(nm, "accepted foo = 1"))
    if (inherits(err, "error")) {
      expect_match(conditionMessage(err), "foo", info = nm)
    }
  }
})

# ---- Small gaps ----------------------------------------------------------------

test_that("censoring() stops when a BLQ flag has no limit", {
  p7_quiet()
  d <- lq_data()
  base <- observed(d$obs, x = X, yobs = DV) %>% simulated(d$sim, ysim = DV)
  # lloq given as NULL
  expect_error(
    censoring(base, blq = DV < 5, lloq = NULL),
    "No lloq specified for blq"
  )
  # lloq not finite (the default when observed() was given none)
  expect_error(
    censoring(base, blq = DV < 5, lloq = -Inf),
    "No lloq specified for blq"
  )
  expect_error(
    censoring(base, blq = DV < 5, lloq = NA_real_),
    "No lloq specified for blq"
  )
  expect_error(
    censoring(base, blq = DV < 5),
    "No lloq specified for blq"
  )
  # control: with a limit it works
  expect_no_error(censoring(base, blq = DV < 5, lloq = 5))
})

test_that("vpcstats() warns when the binning was not specified for every stratum", {
  p7_quiet()
  obs <- as.data.table(pmxvpc::obs_data)[MDV == 0]
  sim <- as.data.table(pmxvpc::sim_data)[MDV == 0 & REP <= 5]
  base <- observed(obs, x = TIME, yobs = DV) %>%
    simulated(sim, ysim = DV) %>%
    stratify(~GENDER)
  complete <- base %>%
    binning(bin = "eqcut", nbins = 3)
  expect_no_warning(vpcstats(complete))
  partial <- binning(
    base,
    stratum = list(GENDER = obs$GENDER[1]), bin = "eqcut", nbins = 3
  )
  expect_warning(vpcstats(partial), "There are bins missing")
})

test_that("the first bin of cut_at() is closed on both sides: [b1,b2]", {
  # breaks 2, 4, 6: [2,4], (4,6]; a value on a break goes to the lower bin
  f <- cut_at(c(2, 4, 6))(c(2, 3, 4, 5, 6))
  expect_identical(levels(f), c("[2,4]", "(4,6]"))
  expect_identical(as.character(f), c("[2,4]", "[2,4]", "[2,4]", "(4,6]", "(4,6]"))
  # values below the first break are a bin of their own, above the last one
  f2 <- cut_at(c(2, 4, 6))(c(1, 2, 3, 4, 5, 6, 7))
  expect_identical(levels(f2), c("[1,2)", "[2,4]", "(4,6]", "(6,7]"))
})
