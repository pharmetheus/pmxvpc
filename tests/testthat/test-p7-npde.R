test_that("npde() explains a covariance that cannot be decorrelated", {
  obs <- as.data.table(pmxvpc::obs_data)[MDV == 0]
  sim <- as.data.table(pmxvpc::sim_data)[MDV == 0]
  few <- simulated(observed(obs, x = TIME, yobs = DV), sim[REP <= 5], ysim = DV)
  err <- tryCatch(npde(few, id = ID), error = function(e) e)
  expect_s3_class(err, "error")
  msg <- conditionMessage(err)
  expect_false(grepl("chol.default", msg, fixed = TRUE))
  expect_match(msg, "replicates")
  expect_match(msg, "ID ")
})

test_that("npde() warns when x is not sorted within an ID", {
  obs <- as.data.table(pmxvpc::obs_data)[MDV == 0]
  sim <- as.data.table(pmxvpc::sim_data)[MDV == 0]
  ok <- simulated(observed(obs, x = TIME, yobs = DV), sim, ysim = DV)
  expect_no_warning(npde(ok, id = ID))
  # reverse the rows within each ID, in the simulated data too
  idx <- obs[, .(i = rev(.I)), by = ID]$i
  o2 <- obs[idx]
  s2 <- sim[, .SD[idx], by = REP]
  bad <- simulated(observed(o2, x = TIME, yobs = DV), s2, ysim = DV)
  expect_warning(npde(bad, id = ID), "sorted by ID and time")
})
