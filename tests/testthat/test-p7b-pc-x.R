# A prediction corrected binless VPC with too few uncensored x.

test_that("a prediction corrected stratum with fewer than three uncensored x is an error", {
  d <- sim_small(nid = 40, nrep = 30)
  mx <- d$od[, .(m = max(DV)), by = TIME]
  lloq <- max(mx[TIME >= 2, m]) * 1.01
  base <- observed(d$od, x = TIME, yobs = DV, pred = PRED) %>%
    simulated(d$sd, ysim = DV) %>%
    predcorrect(pred = PRED) %>%
    censoring(lloq = lloq)
  expect_lt(uniqueN(d$od[DV >= lloq, TIME]), 3)
  for (opt in c(TRUE, FALSE)) {
    expect_error(
      base %>%
        binless(optimize = opt, lambda = if (opt) NULL else g_L) %>%
        vpcstats(),
      "at least three distinct values among the uncensored",
      label = paste("optimize =", opt)
    )
  }
  # stratified: only the stratum that is short of x is named
  d$od[GRP == "B", DV := DV * 20]
  d$sd[GRP == "B", DV := DV * 20]
  lloq <- max(d$od[GRP == "A" & TIME >= 2, DV]) * 1.01
  expect_lt(d$od[GRP == "A" & DV >= lloq, uniqueN(TIME)], 3)
  expect_gte(d$od[GRP == "B" & DV >= lloq, uniqueN(TIME)], 3)
  s <- observed(d$od, x = TIME, yobs = DV, pred = PRED) %>%
    simulated(d$sd, ysim = DV) %>%
    stratify(~GRP) %>%
    predcorrect(pred = PRED) %>%
    censoring(lloq = lloq)
  expect_error(
    s %>% binless(optimize = FALSE, lambda = g_L) %>% vpcstats(),
    "[0-9] in stratum A[^B]*$"
  )
})
