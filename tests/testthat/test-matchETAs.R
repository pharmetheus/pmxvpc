# The matching step of the propensity-score-matched VPC (pmVPC): matchETAs().

skip_pmvpc <- function() {
  skip_if_not_installed("MatchIt")
  skip_if_not_installed("optmatch")
}

pm_omega <- matrix(c(0.25, 0.05, 0.05, 0.09), 2, 2,
  dimnames = list(c("ETA1", "ETA2"), c("ETA1", "ETA2"))
)

# One row per subject, with estimates drawn from pm_omega.
pm_etas <- function(n = 20, seed = 11) {
  set.seed(seed)
  z <- matrix(stats::rnorm(n * 2), n, 2) %*% chol(pm_omega)
  data.frame(ID = seq_len(n) * 10, ETA1 = z[, 1], ETA2 = z[, 2])
}

# The drawn sets of every replicate, drawn as matchETAs() draws them.
pm_draws <- function(n, omega, nrep, seed) {
  set.seed(seed)
  pmxvpc:::.drawETAs(n = n, omega = omega, nrep = nrep)
}

# The rows of a matrix as strings, so that sets of rows can be compared.
row_keys <- function(m) unname(apply(signif(as.matrix(m), 12), 1, paste, collapse = "|"))

test_that("the result has one row per subject and replicate, and each drawn set is used once", {
  skip_pmvpc()
  etas <- pm_etas(n = 15)
  res <- matchETAs(etas, omega = pm_omega, nrep = 4, seed = 3)
  expect_s3_class(res, "data.frame")
  expect_identical(names(res), c("REP", "ID", "ETA1", "ETA2"))
  expect_identical(nrow(res), 15L * 4L)
  expect_identical(res$REP, rep(1:4, each = 15))
  expect_identical(res$ID, rep(etas$ID, 4))
  draws <- pm_draws(n = 15, omega = pm_omega, nrep = 4, seed = 3)
  for (r in 1:4) {
    handed <- row_keys(res[res$REP == r, c("ETA1", "ETA2")])
    drawn <- row_keys(draws[[r]])
    expect_false(anyDuplicated(drawn) > 0)
    expect_identical(sort(handed), sort(drawn))
  }
})

test_that("with one ETA and no ties, the k-th lowest estimate gets the k-th lowest draw", {
  skip_pmvpc()
  # Estimates and draws are in well separated pairs, so that the optimal
  # one-to-one matching is unique: every other assignment costs more. With
  # random values the optimum is often not unique (for x1 < x2 < y1 < y2 both
  # assignments have the same total distance), so the ordering is not tested
  # on random draws.
  est <- matrix(c(30, 10, 50, 20, 40), ncol = 1)
  draws <- matrix(c(41, 19, 9, 52, 31), ncol = 1)
  idx <- pmxvpc:::.matchOne(est = est, draws = draws, match = 1)
  expect_identical(as.vector(draws[idx, 1]), c(31, 9, 52, 19, 41))
  expect_identical(sort(idx), 1:5)
})

test_that("matchETAs() hands each subject the drawn set chosen by the matching of its replicate", {
  skip_pmvpc()
  etas <- pm_etas(n = 10)
  res <- matchETAs(etas, omega = pm_omega, match = "ETA2", nrep = 3, seed = 17)
  draws <- pm_draws(n = 10, omega = pm_omega, nrep = 3, seed = 17)
  est <- as.matrix(etas[, c("ETA1", "ETA2")])
  for (r in 1:3) {
    idx <- pmxvpc:::.matchOne(est = est, draws = draws[[r]], match = 2)
    expect_equal(
      as.matrix(res[res$REP == r, c("ETA1", "ETA2")]), draws[[r]][idx, ],
      ignore_attr = TRUE
    )
  }
})

test_that("with matching on a subset, the ETAs outside the subset stay with their drawn set", {
  skip_pmvpc()
  # On the first column alone the matching is unique: estimate 1 goes to
  # draw 3, estimate 2 to draw 1 and estimate 3 to draw 2. The other columns
  # point to other draws, and must not change the matching.
  est <- cbind(c(0, 10, 20), c(5, 0, -5), c(-3, 3, 0))
  draws <- cbind(c(10.5, 20.5, 0.5), c(5, 0, -5), c(-3, 3, 0))
  idx <- pmxvpc:::.matchOne(est = est, draws = draws, match = 1)
  expect_identical(idx, c(3L, 1L, 2L))
  # Matching on all three columns is a different problem with another answer.
  expect_false(identical(pmxvpc:::.matchOne(est = est, draws = draws, match = 1:3), idx))

  # Through matchETAs(), the complete drawn sets stay together.
  om3 <- diag(c(0.2, 0.1, 0.3))
  om3[1, 2] <- om3[2, 1] <- 0.05
  set.seed(8)
  z <- matrix(stats::rnorm(30), 10, 3) %*% chol(om3)
  etas <- data.frame(id = 1:10, CL = z[, 1], V = z[, 2], KA = z[, 3])
  res <- matchETAs(etas, omega = om3, id = "id", match = "CL", nrep = 3, seed = 21)
  expect_identical(names(res), c("REP", "id", "CL", "V", "KA"))
  draws3 <- pm_draws(n = 10, omega = om3, nrep = 3, seed = 21)
  for (r in 1:3) {
    handed <- row_keys(res[res$REP == r, c("CL", "V", "KA")])
    expect_identical(sort(handed), sort(row_keys(draws3[[r]])))
  }
})

test_that("the drawn sets have the covariance of omega, and a seed makes the result reproducible", {
  skip_pmvpc()
  set.seed(99)
  draws <- pmxvpc:::.drawETAs(n = 1000, omega = pm_omega, nrep = 100)
  expect_length(draws, 100)
  all <- do.call(rbind, draws)
  expect_identical(dim(all), c(100000L, 2L))
  expect_equal(colMeans(all), c(0, 0), tolerance = 0.005, ignore_attr = TRUE)
  expect_equal(stats::cov(all), unname(pm_omega), tolerance = 0.02, ignore_attr = TRUE)

  etas <- pm_etas(n = 12)
  a <- matchETAs(etas, omega = pm_omega, nrep = 3, seed = 42)
  b <- matchETAs(etas, omega = pm_omega, nrep = 3, seed = 42)
  c <- matchETAs(etas, omega = pm_omega, nrep = 3, seed = 43)
  expect_identical(a, b)
  expect_false(identical(a$ETA1, c$ETA1))

  # A seed leaves the random numbers of the session as they were.
  set.seed(1)
  before <- stats::runif(1)
  set.seed(1)
  matchETAs(etas, omega = pm_omega, nrep = 2, seed = 42)
  expect_identical(stats::runif(1), before)
})

test_that("identical rows of a subject are reduced to one", {
  skip_pmvpc()
  etas <- pm_etas(n = 8)
  long <- etas[rep(seq_len(8), each = 3), ]
  expect_identical(
    matchETAs(long, omega = pm_omega, nrep = 2, seed = 4),
    matchETAs(etas, omega = pm_omega, nrep = 2, seed = 4)
  )
})

test_that("input errors are reported", {
  skip_pmvpc()
  etas <- pm_etas(n = 8)

  bad <- rbind(etas, transform(etas[3, ], ETA1 = 0.5))
  expect_error(
    matchETAs(bad, omega = pm_omega, nrep = 2),
    "ID 30 has more than one set of ETAs"
  )

  na <- etas
  na$ETA2[4] <- NA
  expect_error(matchETAs(na, omega = pm_omega, nrep = 2), "missing values.*ETA2")
  na_id <- etas
  na_id$ID[2] <- NA
  expect_error(matchETAs(na_id, omega = pm_omega, nrep = 2), "missing values.*ID")

  expect_error(
    matchETAs(cbind(etas, ETA3 = 0), omega = pm_omega, nrep = 2),
    "3 ETA columns.*2 rows"
  )
  swapped <- etas[, c("ID", "ETA2", "ETA1")]
  expect_error(
    matchETAs(swapped, omega = pm_omega, nrep = 2),
    "same order"
  )

  not_pd <- matrix(c(0.25, 0.3, 0.3, 0.09), 2, 2)
  expect_error(
    matchETAs(etas, omega = not_pd, nrep = 2),
    "`omega` must be positive definite. Leave out an ETA",
    fixed = TRUE
  )
  not_sym <- matrix(c(0.25, 0.05, 0.01, 0.09), 2, 2)
  expect_error(matchETAs(etas, omega = not_sym, nrep = 2), "symmetric")

  expect_error(
    matchETAs(etas, omega = pm_omega, match = c("ETA1", "ETA9"), nrep = 2),
    "`match`.*ETA9"
  )
  expect_error(matchETAs(etas, omega = pm_omega, id = "SUBJ", nrep = 2), "SUBJ")
  expect_error(matchETAs(etas, omega = pm_omega, nrep = 0), "nrep")
  expect_error(matchETAs(etas, omega = pm_omega, nrep = 2.5), "nrep")
  expect_error(matchETAs(etas[1, ], omega = pm_omega, nrep = 2), "at least two subjects")
  expect_error(
    matchETAs(transform(etas, ETA2 = "a"), omega = pm_omega, nrep = 2),
    "numeric"
  )
})

test_that("matchETAs() names MatchIt and optmatch when they are not installed", {
  # The check is replaced by hand rather than with local_mocked_bindings(),
  # which needs testthat >= 3.1.7 (CI has 3.1.5).
  missing <- get(".pmvpc_missing", envir = asNamespace("pmxvpc"))
  withr::defer(utils::assignInNamespace(".pmvpc_missing", missing, ns = "pmxvpc"))

  utils::assignInNamespace(".pmvpc_missing", function() "optmatch", ns = "pmxvpc")
  expect_error(
    matchETAs(pm_etas(n = 5), omega = pm_omega, nrep = 2),
    "matchETAs() needs the packages MatchIt and optmatch. Not installed: optmatch.",
    fixed = TRUE
  )
  utils::assignInNamespace(
    ".pmvpc_missing", function() c("MatchIt", "optmatch"),
    ns = "pmxvpc"
  )
  expect_error(
    matchETAs(pm_etas(n = 5), omega = pm_omega, nrep = 2),
    "Not installed: MatchIt, optmatch.",
    fixed = TRUE
  )
})

# The study of the two tests below: 80 subjects whose dosing intervals were
# adapted to measured troughs (tests/testthat/helper-pmvpc.R), the ETAs
# estimated for them, and 100 replicates of ETAs drawn at random and of
# matched ETAs.
pmv_case <- function() {
  st <- pmv_study(n = 80, seed = 1)
  est <- pmv_ebe(st)
  set.seed(2)
  random <- lapply(1:100, function(r) matrix(stats::rnorm(160), 80, 2) %*% chol(pmv_omega))
  m <- matchETAs(est, omega = pmv_omega, nrep = 100, seed = 101)
  matched <- lapply(1:100, function(r) as.matrix(m[m$REP == r, c("ETA1", "ETA2")]))
  list(study = st, random = random, matched = matched)
}

test_that("with adapted dosing intervals, the ordinary VPC of the true model fails and the pmVPC does not", {
  skip_pmvpc()
  case <- pmv_case()
  set.seed(201)
  matched <- pmv_simulate(case$study, case$matched)
  ordinary <- pmv_simulate(case$study, case$random)
  # 6 bins times 3 percentiles: 18 observed percentiles. With the default
  # 90% intervals, about 2 are outside by chance. Over the studies of seeds 1
  # to 8 (2026-12-11, 100 replicates), 0 to 6 (mean 1.6) were outside the
  # intervals of the matched simulations, against 9 to 11 for the ordinary VPC.
  expect_gte(pmv_outside(case$study$obs, ordinary), 8)
  expect_lte(pmv_outside(case$study$obs, matched), 3)
})

test_that("the pmVPC of a model with a wrong clearance fails", {
  skip_pmvpc()
  case <- pmv_case()
  set.seed(201)
  wrong <- pmv_simulate(case$study, case$matched, cl = 1.5 * pmv_theta[["CL"]])
  expect_gte(pmv_outside(case$study$obs, wrong), 12)
})
