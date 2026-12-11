# addPlannedRows(): the observed data hold only the records with an
# observation; the helper adds the planned records after dropout from one
# replicate of the simulated design, so that the rows are paired.

testthat::local_edition(3)

# The bundled example as observed data usually are: without the planned
# records after dropout and without a flag.
planned_obs <- function() {
  obs <- pmxvpc::dropout_obs
  obs <- obs[obs$MISS == 0, names(obs) != "MISS"]
  rownames(obs) <- NULL
  obs
}
planned_design <- function() {
  sim <- pmxvpc::dropout_sim
  sim[sim$REP == 1, ]
}

test_that("addPlannedRows() returns the observed data with the rows of the design, in its order", {
  obs <- planned_obs()
  res <- addPlannedRows(obs, planned_design(), by = c("ID", "TIME"), dv = "CFB")
  expect_s3_class(res, "data.frame")
  expect_identical(names(res), c(names(obs), "MISS"))
  # dropout_obs is the same study with the planned records in place
  expect_equal(res, pmxvpc::dropout_obs[names(res)], ignore_attr = TRUE)
  expect_identical(res$MISS, as.integer(pmxvpc::dropout_obs$MISS))
})

test_that("an added row takes the shared columns from the design, a missing DV and flag 1", {
  obs <- data.frame(
    ID = c(1, 1, 2), TIME = c(1, 2, 1), DV = c(5, 6, 7),
    WT = c(70, 70, 80), NOTE = c("a", "b", "c")
  )
  design <- data.frame(
    REP = 1, ID = c(1, 1, 1, 2, 2, 2), TIME = c(1, 2, 3, 1, 2, 3),
    DV = 101:106, WT = c(71, 71, 71, 81, 81, 81), PRED = 11:16
  )
  res <- addPlannedRows(obs, design)
  expect_identical(names(res), c("ID", "TIME", "DV", "WT", "NOTE", "MISS"))
  expect_equal(res$ID, design$ID)
  expect_equal(res$TIME, design$TIME)
  expect_identical(res$MISS, c(0L, 0L, 1L, 0L, 1L, 1L))
  # the simulated DV of the design row is not taken
  expect_equal(res$DV, c(5, 6, NA, 7, NA, NA))
  # observed rows keep their values, added rows take those of the design
  expect_equal(res$WT, c(70, 70, 71, 80, 81, 81))
  # a column of the observed data alone is missing in the added rows
  expect_identical(res$NOTE, c("a", "b", NA, "c", NA, NA))
})

test_that("the rows of the result follow the design, whatever the order of the observed data", {
  obs <- planned_obs()
  set.seed(1)
  shuffled <- obs[sample(nrow(obs)), ]
  res <- addPlannedRows(shuffled, planned_design(), by = c("ID", "TIME"), dv = "CFB")
  expect_equal(res, pmxvpc::dropout_obs[names(res)], ignore_attr = TRUE)
})

test_that("addPlannedRows() stops for an observed row without a partner in the design", {
  obs <- planned_obs()
  obs$TIME[c(7, 20)] <- obs$TIME[c(7, 20)] + 1
  expect_error(
    addPlannedRows(obs, planned_design(), by = c("ID", "TIME"), dv = "CFB"),
    "2 of the 308 rows of `obs` have no row in `design`.*The first is row 7 \\(ID = 4, TIME = 169\\)"
  )
})

test_that("addPlannedRows() stops when the by columns do not identify one row", {
  obs <- planned_obs()
  expect_error(
    addPlannedRows(obs, pmxvpc::dropout_sim, by = c("ID", "TIME"), dv = "CFB"),
    "Several rows of `design` have the same values"
  )
  expect_error(
    addPlannedRows(rbind(obs, obs[3, ]), planned_design(), by = c("ID", "TIME"), dv = "CFB"),
    "Several rows of `obs` have the same values in the `by` columns \\(ID = 2, TIME = 336\\)"
  )
})

test_that("addPlannedRows() stops for wrong column arguments", {
  obs <- planned_obs()
  design <- planned_design()
  expect_error(addPlannedRows(obs, design, by = c("ID", "VISIT"), dv = "CFB"), "`VISIT` is not in `obs`")
  expect_error(addPlannedRows(obs, design[names(design) != "TIME"], by = c("ID", "TIME"), dv = "CFB"), "`TIME` is not in `design`")
  expect_error(addPlannedRows(obs, design, by = c("ID", "TIME")), "The `dv` column `DV` is not in `obs`")
  expect_error(addPlannedRows(obs, design, by = c("ID", "TIME"), dv = "CFB", flag = "DOSE"), "already has a column `DOSE`")
  expect_error(addPlannedRows(obs, design, by = c("ID", "CFB"), dv = "CFB"), "`dv` cannot be one of the `by` columns")
  obs$TIME[2] <- NA
  expect_error(addPlannedRows(obs, design, by = c("ID", "TIME"), dv = "CFB"), "`TIME` has missing values")
})

test_that("addPlannedRows() returns a data.table for a data.table", {
  obs <- data.table::as.data.table(planned_obs())
  res <- addPlannedRows(obs, planned_design(), by = c("ID", "TIME"), dv = "CFB")
  expect_s3_class(res, "data.table")
  expect_identical(nrow(res), 400L)
  # the input is not changed by reference
  expect_false("MISS" %in% names(obs))
})

test_that("a factor column gets the values of the design in the added rows", {
  obs <- data.frame(ID = c(1, 2), TIME = c(1, 1), DV = c(5, 7), ARM = factor(c("A", "B")))
  design <- data.frame(ID = c(1, 1, 2, 2), TIME = c(1, 2, 1, 2), ARM = c("A", "A", "B", "C"))
  res <- addPlannedRows(obs, design)
  expect_identical(as.character(res$ARM), c("A", "A", "B", "C"))
  expect_identical(levels(res$ARM), c("A", "B", "C"))
})

test_that("the VPC from addPlannedRows() equals the VPC of data with the planned rows in place", {
  obs <- addPlannedRows(planned_obs(), planned_design(), by = c("ID", "TIME"), dv = "CFB")
  run <- function(o) {
    vpc <- simulated(observed(o, x = TIME / 168, yobs = CFB), pmxvpc::dropout_sim, ysim = CFB, check = c(ID, TIME))
    vpc <- dropout(vpc, obs = MISS == 1, sim = MISS == 1)
    vpcstats(binning(vpc, bin = TIME / 168))
  }
  a <- run(obs)
  b <- run(pmxvpc::dropout_obs)
  expect_equal(a$stats, b$stats)
  expect_equal(a$pctmiss, b$pctmiss)
})
