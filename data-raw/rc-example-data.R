# Builds the example data for refcorrect() and refcorrectCFB():
# rc_obs, rc_sim, rc_ref, rc_sim_pred and rc_ref_pred in data/.
#
# A synthetic one-compartment PK model with first-order absorption and an Emax
# response for the change from baseline (CFB, in per cent). 36 subjects get 100,
# 200 or 400 mg and are sampled at seven times. rc_sim holds 25 replicates of
# the study design; rc_ref the same replicates with every subject given the
# reference dose of 200 mg. The data are not from any real study.
#
# Run from the package root: Rscript data-raw/rc-example-data.R

set.seed(20261001)

n_id <- 36
times <- c(0.5, 1, 2, 4, 8, 12, 24)
nrep <- 25
ref_dose <- 200

design <- data.frame(
  ID = rep(seq_len(n_id), each = length(times)),
  TIME = rep(times, n_id)
)
design$DOSE <- c(100, 200, 400)[(design$ID - 1) %% 3 + 1]
design$REF <- seq_len(nrow(design))

# Population parameters and variability (standard deviations on the log scale)
theta <- c(ka = 1, cl = 5, v = 50, emax = -30, ec50 = 1)
omega <- c(cl = 0.3, v = 0.2, emax = 0.2, ec50 = 0.4)

conc <- function(dose, time, ka, cl, v) {
  ke <- cl / v
  dose / v * ka / (ka - ke) * (exp(-ke * time) - exp(-ka * time))
}
effect <- function(conc, emax, ec50) emax * conc / (ec50 + conc)

# Population predictions
predict_pop <- function(d) {
  p <- conc(d$DOSE, d$TIME, theta["ka"], theta["cl"], theta["v"])
  list(
    PRED = p,
    CFB = effect(p, theta["emax"], theta["ec50"])
  )
}

# One simulated study: new subject parameters and residual errors
simulate_study <- function(d) {
  eta <- matrix(rnorm(n_id * 4), ncol = 4)
  i <- d$ID
  cl <- theta["cl"] * exp(omega["cl"] * eta[i, 1])
  v <- theta["v"] * exp(omega["v"] * eta[i, 2])
  emax <- theta["emax"] * exp(omega["emax"] * eta[i, 3])
  ec50 <- theta["ec50"] * exp(omega["ec50"] * eta[i, 4])
  ci <- conc(d$DOSE, d$TIME, theta["ka"], cl, v)
  list(
    DV = ci * exp(0.2 * rnorm(nrow(d))),
    CFB = effect(ci, emax, ec50) + 3 * rnorm(nrow(d))
  )
}

cols <- function(d, ...) {
  d <- data.frame(d, ...)
  rownames(d) <- NULL
  d
}
round_sig <- function(x) signif(unname(x), 4)

# Observed data: one simulated study
s <- simulate_study(design)
rc_obs <- cols(design[c("REF", "ID", "TIME", "DOSE")],
  DV = round_sig(s$DV), CFB = round_sig(s$CFB)
)

# Simulated data and the same with the reference dose; the simulated
# individuals of a replicate are the same in both.
pred <- predict_pop(design)
ref_design <- design
ref_design$DOSE <- ref_dose
pred_ref <- predict_pop(ref_design)

sim <- ref <- vector("list", nrep)
for (r in seq_len(nrep)) {
  state <- .Random.seed
  s <- simulate_study(design)
  sim[[r]] <- cols(
    cbind(REP = r, design[c("REF", "ID", "TIME", "DOSE")]),
    DV = round_sig(s$DV), PRED = round_sig(pred$PRED),
    CFB = round_sig(s$CFB), PRED_CFB = round_sig(pred$CFB)
  )
  # The same random numbers, the reference dose
  .Random.seed <- state
  s <- simulate_study(ref_design)
  ref[[r]] <- cols(
    cbind(REP = r, ref_design[c("REF", "ID", "TIME", "DOSE")]),
    DV = round_sig(s$DV), PRED = round_sig(pred_ref$PRED),
    CFB = round_sig(s$CFB), PRED_CFB = round_sig(pred_ref$CFB)
  )
}
rc_sim <- do.call(rbind, sim)
rc_ref <- do.call(rbind, ref)

# Population predictions of the change from baseline (CFB) and of the
# concentration (DV), for refcorrectCFB(); DV is needed when the concentration
# is the independent variable and IDV_refcorr = TRUE.
rc_sim_pred <- cols(rc_sim[c("REP", "REF", "ID", "TIME")],
  DV = round_sig(rep(pred$PRED, nrep)),
  CFB = round_sig(rep(pred$CFB, nrep))
)
rc_ref_pred <- cols(rc_ref[c("REP", "REF", "ID", "TIME")],
  DV = round_sig(rep(pred_ref$PRED, nrep)),
  CFB = round_sig(rep(pred_ref$CFB, nrep))
)

save(rc_obs, file = "data/rc_obs.rda", compress = "xz")
save(rc_sim, file = "data/rc_sim.rda", compress = "xz")
save(rc_ref, file = "data/rc_ref.rda", compress = "xz")
save(rc_sim_pred, file = "data/rc_sim_pred.rda", compress = "xz")
save(rc_ref_pred, file = "data/rc_ref_pred.rda", compress = "xz")
