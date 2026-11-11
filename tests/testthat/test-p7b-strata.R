# Strata whose names collide when joined with "." (binless).

g_collide <- function() {
  d <- sim_small(nid = 40, nrep = 30)
  od <- copy(d$od)
  sd <- copy(d$sd)
  od[, A := ifelse(ID %% 2 == 0, 1, 1.5)]
  od[, B := ifelse(ID %% 4 < 2, 5, 5.5)]
  od[A == 1 & B == 5.5, DV := DV * 3]
  sd[, A := rep(od$A, 30)]
  sd[, B := rep(od$B, 30)]
  sd[A == 1 & B == 5.5, DV := DV * 3]
  list(od = od, sd = sd)
}

test_that("strata whose names collide when joined with '.' stay separate", {
  d <- g_collide()
  o <- g_base(d$od, d$sd) %>% stratify(~ A + B)
  # (A = 1, B = 5.5) and (A = 1.5, B = 5) both join to "1.5.5": four strata,
  # not three
  groups <- pmxvpc:::.binlessGroups(o)
  expect_length(groups, 4)
  expect_length(o$strat.split, 4)
  expect_false(anyDuplicated(names(groups)) > 0)
  expect_identical(names(groups), names(o$strat.split))
  expect_equal(sum(lengths(groups)), nrow(d$od))
  v <- o %>%
    binless(optimize = FALSE, lambda = g_L) %>%
    vpcstats()
  expect_equal(nrow(unique(v$stats[, .(A, B)])), 4)
  # each stratum's observed median curve follows its own data (the strata
  # that shared a joined name differ by a factor of about 1.5)
  s <- v$stats[qname == "q0.5" & x == 2]
  for (i in seq_len(nrow(s))) {
    m <- median(d$od[A == s$A[i] & B == s$B[i] & TIME == 2, DV])
    expect_lt(abs(s$y[i] / m - 1), 0.15, label = paste("A", s$A[i], "B", s$B[i]))
  }
})

test_that("a lambda data frame names strata also when their joined names collide", {
  d <- g_collide()
  o <- g_base(d$od, d$sd) %>% stratify(~ A + B)
  lam <- as.data.frame(stats::setNames(
    lapply(1:4, function(k) c(1, 2, 3) + k / 10),
    c("A_1.B_5", "A_1.B_5.5", "A_1.5.B_5", "A_1.5.B_5.5")
  ))
  v <- o %>%
    binless(optimize = FALSE, lambda = lam) %>%
    vpcstats()
  expect_equal(unname(unlist(v$llam.qpred[[1]])), c(1.1, 1.3, 1.2, 1.4))
  # (strata in the order of split(): the first variable varies fastest)
  # a joined name that is ambiguous is not accepted
  bad <- lam
  names(bad)[2:3] <- c("1.5.5", "1.5.5")
  expect_error(
    binless(o, optimize = FALSE, lambda = bad) %>% vpcstats(),
    "one column per stratum"
  )
})

test_that("documented lambda column names keep working", {
  obs <- as.data.table(pmxvpc::obs_data)[MDV == 0]
  sim <- as.data.table(pmxvpc::sim_data)[MDV == 0]
  o <- simulated(observed(obs, x = TIME, yobs = DV), sim, ysim = DV) %>%
    stratify(~GENDER)
  for (nm in list(c("M", "F"), c("GENDER_M", "GENDER_F"))) {
    lam <- as.data.frame(stats::setNames(list(c(3, 5, 2), c(1, 3, 4)), nm))
    v <- binless(o, optimize = FALSE, lambda = lam) %>% vpcstats()
    expect_equal(unlist(v$llam.qpred[[1]]), c(F = 1, M = 3)[names(v$llam.qpred[[1]])])
  }
})
