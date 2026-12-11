# Paired data with dropout flags, for the tests of dropout(). Built on
# sim_small(): an observed table (ID x TIME) and `nrep` replicates of it, each
# with a logical column MISS that flags the records after dropout. The
# observed DV of a flagged record is missing.
#
# `obs` and `sim` give the amount of dropout in the observed data and in every
# simulated replicate:
#   "none"  nobody leaves;
#   "some"  about three subjects in ten leave before the last visit;
#   "most"  every subject but the first leaves before the last visit;
#   "all"   every subject leaves before the last visit.
dropout_small <- function(obs = "some", sim = obs, nid = 20,
                          times = c(1, 2, 4, 8), nrep = 6, seed = 1) {
  d <- sim_small(nid = nid, times = times, nrep = nrep, seed = seed)
  nt <- length(times)
  set.seed(seed + 1000)
  # The flags of one study, in the order of the data (by ID, then TIME).
  flags <- function(kind) {
    early <- function() sample(seq_len(nt - 1), nid, replace = TRUE)
    # the last visit that each subject attends
    last <- switch(kind,
      none = rep(nt, nid),
      some = ifelse(runif(nid) < 0.3, early(), nt),
      most = c(nt, early()[-1]),
      all = early(),
      stop("unknown kind of dropout: ", kind)
    )
    as.vector(vapply(last, function(l) seq_len(nt) > l, logical(nt)))
  }
  d$od[, MISS := flags(obs)]
  d$od[MISS == TRUE, DV := NA_real_]
  d$sd[, MISS := unlist(lapply(seq_len(nrep), function(r) flags(sim)))]
  d
}

# A hand-made paired data set: four subjects, two visits (two bins), three
# replicates. In the second bin the fourth observed record is after dropout
# and has the placeholder DV 0. In the simulated data, replicate 1 has two
# records of bin 2 flagged, replicate 2 all four and replicate 3 one.
dropout_hand <- function() {
  od <- data.frame(
    ID = rep(1:4, 2), TIME = rep(c(1, 2), each = 4),
    DV = c(10, 20, 30, 40, 1, 2, 3, 0),
    MISS = c(rep(0, 7), 1)
  )
  sd <- data.frame(
    REP = rep(1:3, each = 8), ID = rep(1:4, 6), TIME = rep(rep(c(1, 2), each = 4), 3),
    DV = c(
      11, 21, 31, 41, 5, 6, 7, 8,
      12, 22, 32, 42, 1, 3, 5, 7,
      13, 23, 33, 43, 2, 4, 6, 8
    ),
    MISS = c(
      0, 0, 0, 0, 0, 0, 1, 1,
      0, 0, 0, 0, 1, 1, 1, 1,
      0, 0, 0, 0, 0, 0, 0, 1
    )
  )
  list(od = od, sd = sd)
}

# The VPC object of dropout_hand() up to binning(), with or without flags.
dropout_hand_vpc <- function(flags = TRUE, ...) {
  d <- dropout_hand()
  vpc <- simulated(observed(d$od, x = TIME, yobs = DV, ...), d$sd, ysim = DV)
  if (flags) {
    vpc <- dropout(vpc, obs = MISS == 1, sim = MISS == 1)
  }
  binning(vpc, bin = TIME)
}

# Paired data for a reference correction with dropout flags: eight subjects,
# four visits, `nrep` replicates, with the simulated data, the reference data
# (other times, a higher prediction) and the prediction data sets that the
# correction of the independent variable reads. MISS flags the records after
# dropout: in the observed data the last visit of subjects 1 to 3 and the
# last two visits of subject 4, with the observed DV `placeholder`; in the
# simulated data about one record in five, from the third visit on.
dropout_rc <- function(placeholder = NA_real_, nrep = 6) {
  set.seed(20261211)
  times <- c(1, 2, 4, 8)
  n_id <- 8
  obs <- data.frame(ID = rep(seq_len(n_id), each = 4), TIME = rep(times, n_id))
  n <- nrow(obs)
  obs$PRED <- 10 * exp(-0.15 * obs$TIME) + 1
  obs$DV <- obs$PRED * exp(rnorm(n, 0, 0.3))
  obs$REF <- seq_len(n)
  make_sim <- function(tshift, scale) {
    s <- obs[rep(seq_len(n), nrep), c("ID", "TIME", "PRED")]
    s$TIME <- (s$TIME + tshift) * exp(rnorm(n * nrep, 0, 0.1))
    s$PRED <- scale * 10 * exp(-0.15 * s$TIME) + 1
    s$REP <- rep(seq_len(nrep), each = n)
    s$REF <- rep(seq_len(n), nrep)
    s$DV <- s$PRED * exp(rnorm(n * nrep, 0, 0.3))
    rownames(s) <- NULL
    s
  }
  sim <- make_sim(0, 1)
  ref <- make_sim(0.5, 1.2)
  pred_sim <- sim
  pred_sim$TIME <- sim$TIME * 0.95
  pred_ref <- ref
  pred_ref$TIME <- ref$TIME * 1.1
  obs$FULL <- obs$DV
  obs$MISS <- (obs$ID <= 4 & obs$TIME == 8) | (obs$ID == 4 & obs$TIME == 4)
  obs$DV[obs$MISS] <- placeholder
  sim$MISS <- rep(times, n_id * nrep) >= 4 & runif(n * nrep) < 0.2
  list(obs = obs, sim = sim, ref = ref, pred_sim = pred_sim, pred_ref = pred_ref)
}
