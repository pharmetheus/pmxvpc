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
