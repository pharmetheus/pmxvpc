# A synthetic study with dosing intervals adapted to measured troughs, after
# Case 1 of Hughes, Bergstrand and Keizer (Clin Pharmacol Ther 2026). Used by
# the tests of the pmVPC, and sourced by data-raw/pm-example-data.R, which
# builds the bundled example from the same model and design.
#
# One-compartment model with intravenous bolus doses of 4000 units. Every
# subject starts on a dose every 12 hours. Troughs are measured at 23.5 hours
# and then every 48 hours (six in all). After each of the first five troughs,
# the dosing interval from the next dose on is adapted: the new interval is the
# value of the grid closest, on the log scale, to the current interval times
# the measured trough divided by the target trough of 12.5. A subject with a
# high clearance therefore ends up on short intervals, and the design holds
# information about the individual parameters.

pmv_theta <- c(CL = 8.66, V = 100)
pmv_omega <- matrix(c(0.25, 0, 0, 0.09), 2, 2,
  dimnames = list(c("ETA1", "ETA2"), c("ETA1", "ETA2"))
)
pmv_prop <- 0.2
pmv_dose <- 4000
pmv_grid <- c(4, 6, 8, 12, 24, 48)
pmv_target <- 12.5
pmv_tobs <- 23.5 + 48 * 0:5
# Each dosing segment starts at one of these times and lasts until the next
# (the last one until 264 hours). The interval of the first segment is 12 h.
pmv_seg_start <- c(0, 24 + 48 * 0:4)
pmv_seg_end <- c(pmv_seg_start[-1], 264)

# The concentrations at times `t` after bolus doses at times `td`.
pmv_conc <- function(t, td, cl, v) {
  vapply(t, function(ti) {
    sum(pmv_dose / v * exp(-cl / v * (ti - td[td < ti])))
  }, numeric(1))
}

# Dose times for one interval per segment.
pmv_dose_times <- function(tau) {
  unlist(lapply(seq_along(tau), function(k) {
    seq(pmv_seg_start[k], by = tau[k], length.out = (pmv_seg_end[k] - pmv_seg_start[k]) / tau[k])
  }))
}

# Runs the adapted design for one subject with the given ETAs. Returns the
# intervals of the six segments and the six measured troughs.
pmv_adapt_subject <- function(eta) {
  cl <- pmv_theta[["CL"]] * exp(eta[1])
  v <- pmv_theta[["V"]] * exp(eta[2])
  tau <- c(12, rep(NA_real_, 5))
  dv <- numeric(6)
  for (k in 1:6) {
    td <- pmv_dose_times(tau[seq_len(k)])
    ipred <- pmv_conc(pmv_tobs[k], td, cl, v)
    dv[k] <- ipred * (1 + pmv_prop * stats::rnorm(1))
    if (k < 6) {
      want <- tau[k] * dv[k] / pmv_target
      tau[k + 1] <- pmv_grid[which.min(abs(log(pmv_grid) - log(max(want, 1e-3))))]
    }
  }
  list(tau = tau, dv = dv)
}

# One observed study of `n` subjects. Returns the observations (ID, TIME, DV,
# PRED), the intervals per subject and segment (`tau`, n x 6) and the true ETAs.
pmv_study <- function(n, seed) {
  set.seed(seed)
  eta <- matrix(stats::rnorm(n * 2), n, 2) %*% chol(pmv_omega)
  tau <- matrix(NA_real_, n, 6)
  dv <- matrix(NA_real_, n, 6)
  for (i in seq_len(n)) {
    s <- pmv_adapt_subject(eta[i, ])
    tau[i, ] <- s$tau
    dv[i, ] <- s$dv
  }
  pred <- t(apply(tau, 1, function(ti) {
    pmv_conc(pmv_tobs, pmv_dose_times(ti), pmv_theta[["CL"]], pmv_theta[["V"]])
  }))
  obs <- data.frame(
    ID = rep(seq_len(n), each = 6),
    TIME = rep(pmv_tobs, n),
    DV = as.vector(t(dv)),
    PRED = as.vector(t(pred))
  )
  list(obs = obs, tau = tau, eta = eta)
}

# Simulates the design of a study (the adapted intervals kept as they were)
# once per replicate, with the ETAs of each replicate in `eta`: a list of n x 2
# matrices, one per replicate. `cl` replaces the typical clearance.
pmv_simulate <- function(study, eta, cl = pmv_theta[["CL"]]) {
  n <- nrow(study$tau)
  td <- lapply(seq_len(n), function(i) pmv_dose_times(study$tau[i, ]))
  sims <- lapply(seq_along(eta), function(r) {
    ipred <- unlist(lapply(seq_len(n), function(i) {
      pmv_conc(
        pmv_tobs, td[[i]], cl * exp(eta[[r]][i, 1]),
        pmv_theta[["V"]] * exp(eta[[r]][i, 2])
      )
    }))
    data.frame(
      REP = r, ID = study$obs$ID, TIME = study$obs$TIME,
      DV = ipred * (1 + pmv_prop * stats::rnorm(length(ipred))),
      PRED = study$obs$PRED
    )
  })
  do.call(rbind, sims)
}

# Maximum a posteriori estimates of the ETAs of each subject (the empirical
# Bayes estimates of an estimation step with MAXEVAL=0 at the true parameters).
pmv_ebe <- function(study) {
  n <- nrow(study$tau)
  omega_inv <- solve(pmv_omega)
  est <- t(vapply(seq_len(n), function(i) {
    td <- pmv_dose_times(study$tau[i, ])
    y <- study$obs$DV[study$obs$ID == i]
    ofv <- function(eta) {
      ipred <- pmv_conc(
        pmv_tobs, td, pmv_theta[["CL"]] * exp(eta[1]),
        pmv_theta[["V"]] * exp(eta[2])
      )
      s2 <- (pmv_prop * ipred)^2
      sum((y - ipred)^2 / s2 + log(s2)) + drop(eta %*% omega_inv %*% eta)
    }
    stats::optim(c(0, 0), ofv, method = "BFGS")$par
  }, numeric(2)))
  data.frame(ID = seq_len(n), ETA1 = est[, 1], ETA2 = est[, 2])
}

# The number of observed percentiles outside the simulated interval of the
# same percentile, over all bins of a VPC binned on the nominal times.
pmv_outside <- function(obs, sim) {
  v <- observed(obs, x = TIME, yobs = DV) %>%
    simulated(sim, ysim = DV) %>%
    binning(bin = TIME) %>%
    vpcstats()
  sum(v$stats$y < v$stats$lo | v$stats$y > v$stats$hi)
}
