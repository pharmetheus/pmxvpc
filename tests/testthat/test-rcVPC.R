# rcVPC on the example data in inst/extdata/rcVPC (50 replicates of a PK-PD
# simulation, written by data-raw/thin-extdata.R). The data are read with
# pmxdata, as in the report template.

read_rcvpc_example <- function() {
  modDevDir <- system.file("extdata", "rcVPC", package = "pmxvpc")
  factorFile <- file.path(modDevDir, "FactorsColors.csv")
  Cnames <- c(
    "REP", "REF", "STUDY", "ID", "TIME", "TYPE", "DOSE", "AMT",
    "ADDL", "II", "MDV", "DV", "PRED", "WTE", "CP", "CSS", "CDV"
  )
  read_sim <- function(runno) {
    obj <- pmxdata::sim_obj(
      runno = runno, modDevDir = modDevDir, fileType = "vpctab",
      asCsv = TRUE, factorFilename = factorFile
    )
    d <- pmxdata::sim_data(obj,
      header = FALSE, headerNames = Cnames, addFactors = TRUE
    )
    d[d$TYPE == 1, ]
  }
  gof <- pmxdata::gof_data(
    skip = 0, runno = 1, modDevDir = modDevDir, fileType = "xptab",
    asCsv = TRUE, factorFilename = factorFile
  )
  odata <- pmxdata::plot_data(gof, addFactors = TRUE)
  list(
    odata = odata[odata$TYPE == 1, ],
    sdata = read_sim(2),
    refdata = read_sim(3)
  )
}

test_that("refcorrect vpcstats is correct", {
  skip_if_not_installed("pmxdata")
  d <- read_rcvpc_example()

  rcVPC <- observed(d$odata, x = TIME, yobs = DV) %>%
    simulated(d$sdata, ysim = DV) %>%
    refcorrect(
      refdata = d$refdata,
      yref = DV,
      xref = TIME,
      ypred = PRED
    ) %>%
    binning(bin = TIME) %>%
    vpcstats(qpred = c(0.1, 0.5, 0.9))

  stats <- fread(test_path("ref", "rcVPC_stats.csv"),
    colClasses = c(qname = "factor")
  )
  stats$bin <- as.factor(stats$bin)
  setkeyv(stats, c("xbin"))

  # Check for equality, dispatches to data.table::all.equal method
  testthat::expect_identical(all.equal(rcVPC$stats, stats), TRUE)
})

# The reference-corrected percentiles of refcorrect() written out step by step
# in base R, from the formula in ?refcorrect, for the observation times in
# `times`. It does not call refcorrect(), binning() or vpcstats(). With the
# data of this file it reproduces ref/rcVPC_stats.csv.
test_that("refcorrect percentiles agree with a hand calculation", {
  skip_if_not_installed("pmxdata")
  d <- read_rcvpc_example()
  o <- d$odata
  s <- d$sdata
  r <- d$refdata
  nrep <- length(unique(s$REP))
  n <- nrow(o)
  expect_equal(nrow(s), n * nrep)

  # Pair each simulated record with the reference record of the same REP, REF.
  r <- r[match(paste(s$REP, s$REF), paste(r$REP, r$REF)), ]
  expect_false(anyNA(r$REF))

  # Prediction correction: DV * PRED_ref / PRED_sim, on the log scale.
  ln_sim <- log(s$DV * r$PRED / s$PRED)
  ln_ref <- log(r$DV)
  ln_obs <- log(rep(o$DV, nrep) * r$PRED / s$PRED)

  # Variability correction: the standard deviation per REF across replicates.
  sd_sim <- ave(ln_sim, s$REF, FUN = sd)
  sd_ref <- ave(ln_ref, s$REF, FUN = sd)
  centre <- log(r$PRED)
  sim_c <- exp(centre + (ln_sim - centre) * sd_ref / sd_sim)
  obs_all <- exp(centre + (ln_obs - centre) * sd_ref / sd_sim)
  obs_c <- obs_all[s$REP == min(s$REP)]

  stats <- fread(test_path("ref", "rcVPC_stats.csv"))
  q <- c(0.1, 0.5, 0.9)
  expect_setequal(stats$bin, unique(o$TIME))
  # The bins are the distinct observation times.
  for (tm in unique(stats$bin)) {
    b <- tm
    obs_q <- unname(quantile(obs_c[o$TIME == tm], q, type = 7))
    per_rep <- sapply(split(sim_c[s$TIME == tm], s$REP[s$TIME == tm]),
      quantile, probs = q, type = 7
    )
    for (i in seq_along(q)) {
      got <- stats[bin == b & qname == paste0("q", q[i])]
      expect_equal(got$y, obs_q[i], tolerance = 1e-8)
      expect_equal(got$lo, unname(quantile(per_rep[i, ], 0.05, type = 7)),
        tolerance = 1e-8
      )
      expect_equal(got$md, unname(quantile(per_rep[i, ], 0.5, type = 7)),
        tolerance = 1e-8
      )
      expect_equal(got$hi, unname(quantile(per_rep[i, ], 0.95, type = 7)),
        tolerance = 1e-8
      )
    }
  }
})
