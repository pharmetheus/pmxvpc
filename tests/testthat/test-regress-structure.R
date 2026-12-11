# Regression tests for the binned continuous statistics with paired rows.
#
# The snapshots were recorded with the code of 1.3.0, before the simulated rows
# got strata, bins, limits and PRED of their own (1.4.0). With paired rows,
# where every replicate has the rows of the observed data, every number must
# stay the same. A change that moves a value here changes the results of
# existing VPCs: update a snapshot only deliberately, and say why in the commit.

testthat::local_edition(3)

# Bundled continuous example: 550 observations, 20 replicates. The limits
# differ by study, so that a simulated value has to be censored against the
# limit of its own row. PRED is perturbed so that it varies within a bin.
structure_data <- function() {
  obs <- data.table::copy(pmxvpc::obs_data[MDV == 0])
  sim <- data.table::copy(pmxvpc::sim_data[MDV == 0 & REP <= 20])
  obs$PRED <- sim[REP == 1, PRED] * (1 + 0.1 * sin(seq_len(nrow(obs))))
  obs$LLOQ <- ifelse(obs$STUDY == "Study A", 20, 10)
  obs$ULOQ <- ifelse(obs$STUDY == "Study A", 150, 120)
  list(obs = obs, sim = sim)
}

structure_vpc <- function(strat, cens, pc, log = FALSE, pc.first = FALSE) {
  d <- structure_data()
  vpc <- simulated(observed(d$obs, x = TIME, yobs = DV), d$sim, ysim = DV)
  if (cens) {
    vpc <- censoring(vpc, blq = DV < LLOQ, lloq = LLOQ, alq = DV > ULOQ, uloq = ULOQ)
  }
  if (strat) {
    vpc <- stratify(vpc, ~GENDER)
  }
  if (pc && pc.first) {
    vpc <- predcorrect(vpc, pred = PRED, log = log)
  }
  vpc <- binning(vpc, bin = NTIME)
  if (pc && !pc.first) {
    vpc <- predcorrect(vpc, pred = PRED, log = log)
  }
  suppressWarnings(vpcstats(vpc, qpred = c(0.1, 0.5, 0.9)))
}

expect_structure_snapshot <- function(vpc, cens) {
  expect_snapshot_value(as.data.frame(vpc$stats), style = "json2", tolerance = 1e-8)
  if (cens) {
    expect_snapshot_value(as.data.frame(vpc$pctblq), style = "json2", tolerance = 1e-8)
    expect_snapshot_value(as.data.frame(vpc$pctalq), style = "json2", tolerance = 1e-8)
  } else {
    expect_null(vpc$pctblq)
    expect_null(vpc$pctalq)
  }
}

for (strat in c(FALSE, TRUE)) {
  for (cens in c(FALSE, TRUE)) {
    for (pc in c(FALSE, TRUE)) {
      test_that(
        sprintf(
          "paired rows, 1.3.0 output: stratified %s, censored %s, prediction corrected %s",
          strat, cens, pc
        ),
        {
          expect_structure_snapshot(structure_vpc(strat, cens, pc), cens)
        }
      )
    }
  }
}

test_that("paired rows, 1.3.0 output: log-scale correction declared before binning()", {
  vpc <- structure_vpc(strat = TRUE, cens = TRUE, pc = TRUE, log = TRUE, pc.first = TRUE)
  expect_structure_snapshot(vpc, cens = TRUE)
})

test_that("paired rows, 1.3.0 output: exposure-response example by dose", {
  vpc <- observed(pmxvpc::er_obs, x = TIME, yobs = CFB)
  vpc <- simulated(vpc, pmxvpc::er_sim, ysim = CFB)
  vpc <- stratify(vpc, ~DOSE)
  vpc <- binning(vpc, bin = TIME)
  vpc <- vpcstats(vpc)
  expect_structure_snapshot(vpc, cens = FALSE)
})
