# Builds the example data for dropout VPCs:
# dropout_obs, dropout_sim, dropout_ref and dropout_sim_unpaired in data/.
#
# The study is the synthetic sequential PK/PD study of the exposure-response
# example (data-raw/er-example-data.R), with other random numbers: 80 subjects
# get 100, 200, 400 or 800 mg subcutaneously once weekly, half for 6 weeks and
# half for 16 weeks, and the change from baseline (CFB, in per cent) follows an
# Emax function of an effect-compartment concentration.
#
# Dropout: after every visit but the last, a subject leaves the study with a
# probability that rises when the response at that visit is poor (a change
# from baseline close to zero). The same rule is applied to the observed
# study and to every simulated replicate; it is not a fitted model. The
# records after dropout stay in the data as planned rows, with MISS = 1. In
# the observed data their CFB is missing; in the simulated data the simulated
# value is kept, as a simulation of the full design gives it.
#
# dropout_ref is the reference data set for the "shift time" rcVPC: every
# observation is moved to the end of a 16-week treatment at the dose of the
# subject.
#
# dropout_sim_unpaired holds simulations of the same subjects with rows of
# their own, for simulated(paired = FALSE): every record is simulated at a
# time up to 24 hours before or after the planned time, and the records after
# the simulated dropout are absent. It is generated last, so that the random
# numbers of the other data sets do not depend on it.
#
# The data are not from any real study.
#
# Run from the package root: Rscript data-raw/dropout-example-data.R

set.seed(40)

n_id <- 80
nrep <- 50
tau <- 168 # dosing interval (h)
doses <- c(100, 200, 400, 800)

# Dropout rule: logit of the probability of leaving after a visit
drop_int <- 1
drop_slope <- 0.4 # per per cent of change from baseline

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

# Population parameters and variability. The standard deviations are on the
# log scale, except for emax: the maximum decrease is a fraction of the
# baseline, with its variability on the logit scale, so that a change from
# baseline stays above -100%.
theta <- c(
  ka = 0.02, cl = 0.05, v = 10, ke0 = log(2) / 504,
  emax = -25, ec50 = 10
)
omega <- c(ka = 0.2, cl = 0.3, v = 0.2, emax = 0.7, ec50 = 0.5)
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
  emax <- -100 * plogis(qlogis(-theta["emax"] / 100) + omega["emax"] * eta[i, 1])
  ec50 <- theta["ec50"] * exp(omega["ec50"] * eta[i, 2])
  effect(ce, emax, ec50) + sigma * rnorm(length(ce))
}

# The dropout flag of every record of one study with the changes from baseline
# `cfb` (in the order of `design`): 1 for the records after the visit at which
# the subject left.
flag_dropout <- function(cfb) {
  leaves <- runif(length(cfb)) < plogis(drop_int + drop_slope * cfb)
  gone <- lapply(split(leaves, design$ID), function(l) {
    cumsum(c(FALSE, l[-length(l)])) > 0
  })
  as.integer(unsplit(gone, design$ID))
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

# Observed data: one simulated study with dropout. The change from baseline
# of a record after dropout was never measured.
cfb_obs <- round_sig(simulate_pd(ce))
miss_obs <- flag_dropout(cfb_obs)
dropout_obs <- cols(key(design),
  CFB = ifelse(miss_obs == 1, NA, cfb_obs),
  PRED_CFB = round_sig(pred), MISS = miss_obs
)

# Simulated data and the reference; the simulated individuals of a replicate
# are the same in both. The dropout flags come from the simulation of the
# study design.
sim <- ref <- vector("list", nrep)
for (r in seq_len(nrep)) {
  state <- .Random.seed
  cfb_sim <- round_sig(simulate_pd(ce))
  .Random.seed <- state
  cfb_ref <- round_sig(simulate_pd(ce_ref))
  sim[[r]] <- cols(cbind(REP = r, key(design)),
    CFB = cfb_sim, PRED_CFB = round_sig(pred), MISS = flag_dropout(cfb_sim)
  )
  ref[[r]] <- cols(cbind(REP = r, key(ref_design)),
    CFB = cfb_ref, PRED_CFB = round_sig(pred_ref)
  )
}
dropout_sim <- do.call(rbind, sim)
dropout_ref <- do.call(rbind, ref)

# Simulated data with rows of their own: the time of a simulated record
# (TSIM) is up to 24 hours before or after the planned time (TIME), the same
# in every replicate, and the records after the simulated dropout are left
# out. The dropout rule is applied to the simulated values at the visits.
unp_design <- design
unp_design$TIME <- design$TIME + sample(-24:24, nrow(design), replace = TRUE)
ce_unp <- ce_of(unp_design)
pred_unp <- effect(ce_unp, theta["emax"], theta["ec50"])
unp <- vector("list", nrep)
for (r in seq_len(nrep)) {
  cfb_unp <- round_sig(simulate_pd(ce_unp))
  rows <- cols(
    data.frame(
      REP = r, ID = design$ID, TIME = design$TIME, TSIM = unp_design$TIME,
      DOSE = design$DOSE, CTROUGH = round_sig(subjects$CTROUGH[design$ID])
    ),
    CFB = cfb_unp, PRED_CFB = round_sig(pred_unp)
  )
  unp[[r]] <- rows[flag_dropout(cfb_unp) == 0, ]
}
dropout_sim_unpaired <- cols(do.call(rbind, unp))

save(dropout_obs, file = "data/dropout_obs.rda", compress = "xz")
save(dropout_sim, file = "data/dropout_sim.rda", compress = "xz")
save(dropout_ref, file = "data/dropout_ref.rda", compress = "xz")
save(dropout_sim_unpaired, file = "data/dropout_sim_unpaired.rda", compress = "xz")

# Summary of the dropout, for the record
left <- function(d) tapply(d$MISS, d$ID, max)
cat(sprintf(
  "Observed: %d of %d subjects leave early, %d of %d records flagged\n",
  sum(left(dropout_obs)), n_id, sum(dropout_obs$MISS), nrow(dropout_obs)
))
cat(sprintf(
  "Simulated: %.1f%% of the subjects leave early (range over replicates %s)\n",
  100 * mean(dropout_sim$MISS[dropout_sim$TIME %in% (c(6, 16) * tau)]),
  paste(range(tapply(dropout_sim$MISS, dropout_sim$REP, function(m) sum(m[design$TIME %in% (c(6, 16) * tau)]))), collapse = " to ")
))
print(round(100 * tapply(dropout_obs$MISS, dropout_obs$TIME / tau, mean), 1))
print(round(100 * tapply(dropout_sim$MISS, dropout_sim$TIME / tau, mean), 1))
cat(sprintf(
  "Unpaired: %d rows in %d replicates (%s rows per replicate)\n",
  nrow(dropout_sim_unpaired), nrep,
  paste(range(table(dropout_sim_unpaired$REP)), collapse = " to ")
))
