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
