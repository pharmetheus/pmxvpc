# Builds the example data of the propensity-score-matched VPC (pmVPC):
# pm_obs, pm_etas, pm_sim and pm_sim_matched in data/.
#
# A synthetic study after Case 1 of Hughes, Bergstrand and Keizer (Clin
# Pharmacol Ther 2026): a one-compartment model with intravenous bolus doses,
# in which the dosing interval of each subject is adapted to measured troughs.
# The model and the design are coded in tests/testthat/helper-pmvpc.R, which
# the tests of the pmVPC use as well. The data are not from any real study.
#
# The script runs in three steps, with NONMEM runs between them. The control
# streams are in inst/extdata/pmVPC/. NONMEM work folder: the environment
# variable PMVPC_NM_DIR (default ~/wt/pmvpc-nm).
#
#   Rscript data-raw/pm-example-data.R design   # writes pm_obs_nm.csv
#   NONMEM: run1.mod                            # etatab1, predtab1
#   NONMEM: sim1.mod                            # simtab1
#   Rscript data-raw/pm-example-data.R match    # writes pm_sim_nm.csv
#   NONMEM: sim1_pm.mod                         # simtab1_pm
#   Rscript data-raw/pm-example-data.R bundle   # writes data/pm_*.rda
#
# Run from the package root.

pkgload::load_all(quiet = TRUE)
source("tests/testthat/helper-pmvpc.R")

n_id <- 80
nrep <- 100
nm_dir <- Sys.getenv("PMVPC_NM_DIR", path.expand("~/wt/pmvpc-nm"))
step <- commandArgs(trailingOnly = TRUE)[1]

# Reads a NONMEM table file, also one with a TABLE line and a header for each
# subproblem.
read_nm_table <- function(file) {
  lines <- readLines(file.path(nm_dir, file))
  lines <- lines[!startsWith(lines, "TABLE")]
  header <- lines[1]
  lines <- lines[lines != header]
  utils::read.table(text = c(header, lines), header = TRUE)
}

write_nm_csv <- function(d, file) {
  utils::write.csv(d, file.path(nm_dir, file), row.names = FALSE, quote = FALSE)
}

# The NONMEM data of the observed study: one dose record per dosing segment
# (with ADDL and II) and the six troughs of each subject.
nm_data <- function(study) {
  n <- nrow(study$tau)
  doses <- data.frame(
    ID = rep(seq_len(n), each = 6),
    TIME = rep(pmv_seg_start, n),
    AMT = pmv_dose,
    II = as.vector(t(study$tau)),
    EVID = 1, MDV = 1, DV = 0, CMT = 1
  )
  doses$ADDL <- (rep(pmv_seg_end - pmv_seg_start, n)) / doses$II - 1
  # A single dose (an interval as long as the segment) has no II in NONMEM.
  doses$II[doses$ADDL == 0] <- 0
  obs <- data.frame(
    ID = study$obs$ID, TIME = study$obs$TIME, AMT = 0, II = 0, ADDL = 0,
    EVID = 0, MDV = 0, DV = signif(study$obs$DV, 5), CMT = 1
  )
  d <- rbind(doses[names(obs)], obs)
  d[order(d$ID, d$TIME), ]
}

if (identical(step, "design")) {
  study <- pmv_study(n = n_id, seed = 20261211)
  dir.create(nm_dir, showWarnings = FALSE, recursive = TRUE)
  saveRDS(study, file.path(nm_dir, "study.rds"))
  write_nm_csv(nm_data(study), "pm_obs_nm.csv")
} else if (identical(step, "match")) {
  etas <- read_nm_table("etatab1")[, c("ID", "ETA1", "ETA2")]
  matched <- matchETAs(etas, omega = unname(pmv_omega), nrep = nrep, seed = 20261212)
  design <- utils::read.csv(file.path(nm_dir, "pm_obs_nm.csv"))
  sim <- cbind(
    design[rep(seq_len(nrow(design)), nrep), ],
    REP = rep(seq_len(nrep), each = nrow(design))
  )
  sim <- merge(sim, matched, by = c("REP", "ID"))
  names(sim)[names(sim) == "ETA1"] <- "ET1"
  names(sim)[names(sim) == "ETA2"] <- "ET2"
  sim$OID <- sim$ID
  sim$ID <- sim$REP * 1000 + sim$OID
  sim <- sim[order(sim$REP, sim$OID, sim$TIME, -sim$EVID), ]
  sim$DV <- 0
  write_nm_csv(
    sim[, c("ID", "TIME", "AMT", "II", "ADDL", "EVID", "MDV", "DV", "CMT", "ET1", "ET2", "REP", "OID")],
    "pm_sim_nm.csv"
  )
} else if (identical(step, "bundle")) {
  study <- readRDS(file.path(nm_dir, "study.rds"))
  pred <- read_nm_table("predtab1")
  pred <- pred[pred$MDV == 0, ]
  stopifnot(
    nrow(pred) == nrow(study$obs),
    all(pred$ID == study$obs$ID), all(pred$TIME == study$obs$TIME),
    isTRUE(all.equal(pred$PRED, study$obs$PRED, tolerance = 1e-4))
  )

  pm_obs <- data.frame(
    ID = study$obs$ID,
    TIME = study$obs$TIME,
    TAU = as.vector(t(study$tau)),
    DV = signif(study$obs$DV, 5),
    PRED = signif(pred$PRED, 5)
  )
  pm_etas <- read_nm_table("etatab1")[, c("ID", "ETA1", "ETA2")]
  pm_etas[c("ETA1", "ETA2")] <- signif(pm_etas[c("ETA1", "ETA2")], 5)

  sim_table <- function(d) {
    d <- d[d$MDV == 0, ]
    stopifnot(nrow(d) == nrep * nrow(pm_obs))
    out <- data.frame(REP = d$REP, ID = d$ID, TIME = d$TIME, DV = signif(d$DV, 5))
    out <- out[order(out$REP, out$ID, out$TIME), ]
    stopifnot(
      all(out$ID == rep(pm_obs$ID, nrep)),
      all(out$TIME == rep(pm_obs$TIME, nrep))
    )
    out$PRED <- rep(pm_obs$PRED, nrep)
    rownames(out) <- NULL
    out
  }
  pm_sim <- sim_table(read_nm_table("simtab1"))
  matched <- read_nm_table("simtab1_pm")
  matched$ID <- matched$OID
  pm_sim_matched <- sim_table(matched)

  usethis::use_data(pm_obs, pm_etas, pm_sim, pm_sim_matched,
    overwrite = TRUE, compress = "xz"
  )
} else {
  stop("Give the step: design, match or bundle.")
}
