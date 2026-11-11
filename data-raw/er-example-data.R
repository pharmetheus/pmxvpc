# Builds the example data for the exposure-response rcVPC:
# er_obs, er_sim and er_ref in data/.
#
# A synthetic sequential PK/PD analysis. PK: one compartment with first-order
# absorption, subcutaneous doses once weekly. PD: the change from baseline
# (CFB, in per cent) follows an Emax function of an effect-compartment
# concentration, so the effect builds up over several weeks. 80 subjects get
# 100, 200, 400 or 800 mg; half are treated for 6 weeks and half for 16 weeks.
#
# As in a sequential analysis, the individual PK parameters are known (they are
# part of the data) and stay the same in every replicate; the PD random effects
# and the residual errors are simulated anew in each replicate.
#
# er_ref is the reference data set for the "shift time" rcVPC: every
# observation is moved to the end of a 16-week treatment (the trough before the
# 17th dose) at the subject's own dose. CTROUGH is the individual steady-state
# trough concentration, the independent variable of the plot. The data are not
# from any real study.
#
# Run from the package root: Rscript data-raw/er-example-data.R

set.seed(20261111)

n_id <- 80
nrep <- 25
tau <- 168 # dosing interval (h)
doses <- c(100, 200, 400, 800)

subjects <- data.frame(ID = seq_len(n_id))
subjects$DOSE <- doses[(subjects$ID - 1) %% 4 + 1]
subjects$NDOSE <- ifelse(subjects$ID <= n_id / 2, 6, 16)

# Observation weeks: during treatment and one week after the last dose
weeks <- list(`6` = c(1, 2, 3, 4, 6), `16` = c(2, 4, 8, 12, 16))
design <- do.call(rbind, lapply(seq_len(n_id), function(i) {
  data.frame(
    ID = i,
    TIME = weeks[[as.character(subjects$NDOSE[i])]] * tau,
    DOSE = subjects$DOSE[i],
    NDOSE = subjects$NDOSE[i]
  )
}))
design$REF <- seq_len(nrow(design))

# Population parameters and variability (standard deviations on the log scale)
theta <- c(
  ka = 0.02, cl = 0.05, v = 10, ke0 = log(2) / 504,
  emax = -25, ec50 = 10
)
omega <- c(ka = 0.2, cl = 0.3, v = 0.2, emax = 0.2, ec50 = 0.5)
sigma <- 2 # additive residual error of CFB (per cent)

# Individual PK parameters, the same in every replicate
eta_pk <- matrix(rnorm(n_id * 3), ncol = 3)
subjects$KA <- theta["ka"] * exp(omega["ka"] * eta_pk[, 1])
subjects$CL <- theta["cl"] * exp(omega["cl"] * eta_pk[, 2])
subjects$V <- theta["v"] * exp(omega["v"] * eta_pk[, 3])

# Concentration after `ndose` doses every tau hours, by superposition
conc <- function(t, dose, ndose, ka, cl, v) {
  ke <- cl / v
  c <- 0
  for (k in seq_len(ndose) - 1) {
    tk <- t - k * tau
    c <- c + ifelse(tk > 0,
      dose / v * ka / (ka - ke) * (exp(-ke * tk) - exp(-ka * tk)), 0
    )
  }
  c
}

# Steady-state trough concentration
ctrough_ss <- function(dose, ka, cl, v) {
  ke <- cl / v
  dose / v * ka / (ka - ke) *
    (exp(-ke * tau) / (1 - exp(-ke * tau)) - exp(-ka * tau) / (1 - exp(-ka * tau)))
}
subjects$CTROUGH <- with(subjects, ctrough_ss(DOSE, KA, CL, V))

# Effect-compartment concentration at the times `t`, from an hourly grid
ceff <- function(t, dose, ndose, ka, cl, v) {
  grid <- seq(0, max(t))
  cp <- conc(grid, dose, ndose, ka, cl, v)
  ce <- numeric(length(grid))
  k <- theta["ke0"]
  for (j in seq_along(grid)[-1]) {
    ce[j] <- ce[j - 1] * exp(-k) + (cp[j - 1] + cp[j]) / 2 * (1 - exp(-k))
  }
  ce[match(t, grid)]
}

# Effect-compartment concentration of every record, for the design and for the
# reference (all records at week 16, after 16 doses)
ce_of <- function(d) {
  out <- numeric(nrow(d))
  for (i in unique(d$ID)) {
    s <- subjects[i, ]
    rows <- d$ID == i
    out[rows] <- ceff(d$TIME[rows], s$DOSE, d$NDOSE[rows][1], s$KA, s$CL, s$V)
  }
  out
}
ref_design <- design
ref_design$TIME <- 16 * tau
ref_design$NDOSE <- 16
ce <- ce_of(design)
ce_ref <- ce_of(ref_design)

effect <- function(ce, emax, ec50) emax * ce / (ec50 + ce)

# One simulated study: new PD random effects and residual errors
simulate_pd <- function(ce) {
  eta <- matrix(rnorm(n_id * 2), ncol = 2)
  i <- design$ID
  emax <- theta["emax"] * exp(omega["emax"] * eta[i, 1])
  ec50 <- theta["ec50"] * exp(omega["ec50"] * eta[i, 2])
  effect(ce, emax, ec50) + sigma * rnorm(length(ce))
}

cols <- function(d, ...) {
  d <- data.frame(d, ...)
  rownames(d) <- NULL
  d
}
round_sig <- function(x) signif(unname(x), 4)
key <- function(d) {
  cbind(d[c("REF", "ID", "TIME", "DOSE")],
    CTROUGH = round_sig(subjects$CTROUGH[d$ID])
  )
}

# Population predictions: the individual PK and the typical PD
pred <- effect(ce, theta["emax"], theta["ec50"])
pred_ref <- effect(ce_ref, theta["emax"], theta["ec50"])

# Observed data: one simulated study
er_obs <- cols(key(design), CFB = round_sig(simulate_pd(ce)))

# Simulated data and the reference; the simulated individuals of a replicate
# are the same in both
sim <- ref <- vector("list", nrep)
for (r in seq_len(nrep)) {
  state <- .Random.seed
  sim[[r]] <- cols(cbind(REP = r, key(design)),
    CFB = round_sig(simulate_pd(ce)), PRED_CFB = round_sig(pred)
  )
  .Random.seed <- state
  ref[[r]] <- cols(cbind(REP = r, key(ref_design)),
    CFB = round_sig(simulate_pd(ce_ref)), PRED_CFB = round_sig(pred_ref)
  )
}
er_sim <- do.call(rbind, sim)
er_ref <- do.call(rbind, ref)

save(er_obs, file = "data/er_obs.rda", compress = "xz")
save(er_sim, file = "data/er_sim.rda", compress = "xz")
save(er_ref, file = "data/er_ref.rda", compress = "xz")
