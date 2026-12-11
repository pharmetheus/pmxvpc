# The optional check of ID and time in simulated().

idt_obs <- function(d) observed(d$od, x = TIME, yobs = DV)

test_that("check = NULL (the default) changes nothing, even for shuffled data", {
  d <- sim_small(nid = 10, nrep = 3)
  o <- idt_obs(d)
  base <- simulated(o, d$sd, ysim = DV)
  expect_identical(simulated(o, d$sd, ysim = DV, check = NULL)$sim, base$sim)
  shuf <- data.table::copy(d$sd)
  shuf[REP == 2, ID := rev(ID)]
  expect_no_error(simulated(o, shuf, ysim = DV))
})

test_that("a matching data set passes, with bare names, strings and a vector", {
  d <- sim_small(nid = 10, nrep = 3)
  o <- idt_obs(d)
  base <- simulated(o, d$sd, ysim = DV)
  expect_no_error(r1 <- simulated(o, d$sd, ysim = DV, check = c(ID, TIME)))
  expect_no_error(simulated(o, d$sd, ysim = DV, check = ID))
  expect_no_error(simulated(o, d$sd, ysim = DV, check = c("ID", "TIME")))
  cols <- c("ID", "TIME")
  expect_no_error(simulated(o, d$sd, ysim = DV, check = cols))
  expect_identical(r1$sim, base$sim)
})

test_that("a shuffled replicate is an error naming column, replicate, row and values", {
  d <- sim_small(nid = 10, nrep = 3)
  o <- idt_obs(d)
  shuf <- data.table::copy(d$sd)
  idx <- which(shuf$REP == 2)
  shuf[idx, ID := rev(ID)]
  expect_error(
    simulated(o, shuf, ysim = DV, check = c(ID, TIME)),
    "column `ID`.*replicate 2.*row 1.*simulated value 10.*observed value 1"
  )
  # the first mismatching row, not the first row
  shuf2 <- data.table::copy(d$sd)
  shuf2[idx[7], TIME := 99]
  expect_error(
    simulated(o, shuf2, ysim = DV, check = c(ID, TIME)),
    "column `TIME`.*replicate 2.*row 7.*simulated value 99"
  )
})

test_that("a numeric difference within the tolerance passes, outside it fails", {
  d <- sim_small(nid = 10, nrep = 3)
  o <- idt_obs(d)
  near <- data.table::copy(d$sd)
  near[, TIME := TIME * (1 + 3e-5)]
  expect_no_error(simulated(o, near, ysim = DV, check = c(ID, TIME)))
  far <- data.table::copy(d$sd)
  far[, TIME := TIME * (1 + 1e-2)]
  expect_error(simulated(o, far, ysim = DV, check = TIME), "column `TIME`")
  # zero is compared exactly
  d0 <- data.table::copy(d)
  d0$od[1, TIME := 0]
  d0$sd[, TIME := rep(d0$od$TIME, 3)]
  o0 <- idt_obs(d0)
  expect_no_error(simulated(o0, d0$sd, ysim = DV, check = TIME))
  d0$sd[1, TIME := 1e-9]
  expect_error(simulated(o0, d0$sd, ysim = DV, check = TIME), "row 1")
})

test_that("non-numeric columns are compared exactly, NA equals NA", {
  d <- sim_small(nid = 10, nrep = 3)
  o <- idt_obs(d)
  expect_no_error(simulated(o, d$sd, ysim = DV, check = GRP))
  bad <- data.table::copy(d$sd)
  bad[3, GRP := "Z"]
  expect_error(simulated(o, bad, ysim = DV, check = GRP), "column `GRP`.*row 3.*Z")
  d$od[2, GRP := NA]
  d$sd[, GRP := rep(d$od$GRP, 3)]
  expect_no_error(simulated(idt_obs(d), d$sd, ysim = DV, check = GRP))
})

test_that("a column missing from either data set is a clear error", {
  d <- sim_small(nid = 10, nrep = 3)
  d$od[, NOPE := 1]
  o <- idt_obs(d)
  expect_error(
    simulated(o, d$sd, ysim = DV, check = c(ID, NOPE)),
    "`NOPE`.*not.*simulated data"
  )
  nosim <- data.table::copy(d$sd)[, ID := NULL]
  expect_error(
    simulated(o, nosim, ysim = DV, check = ID),
    "`ID`.*not.*simulated data"
  )
  noobs <- data.table::copy(d)
  noobs$od[, ID := NULL]
  expect_error(
    simulated(idt_obs(noobs), d$sd, ysim = DV, check = ID),
    "`ID`.*not.*observed data"
  )
})

test_that("an invalid check argument is an error", {
  d <- sim_small(nid = 10, nrep = 3)
  o <- idt_obs(d)
  expect_error(simulated(o, d$sd, ysim = DV, check = 1), "check")
  expect_error(simulated(o, d$sd, ysim = DV, check = character(0)), "check")
})
