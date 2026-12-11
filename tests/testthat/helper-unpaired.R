# Data for the tests of simulated(paired = FALSE).

# The bundled example with everything a declaration of unpaired rows reads
# from the simulated data: the time, the replicate, the strata, the nominal
# time, the PRED and a limit of quantification. The rows are paired, so the
# paired pipeline is the reference for the unpaired one.
unpaired_bundled <- function(nrep = 6) {
  obs <- as.data.frame(pmxvpc::obs_data)
  sim <- as.data.frame(pmxvpc::sim_data)
  obs <- obs[obs$MDV == 0, ]
  sim <- sim[sim$MDV == 0 & sim$REP <= nrep, ]
  obs$PRED <- sim$PRED[sim$REP == 1]
  obs$LLOQ <- ifelse(obs$STUDY == "Study A", 2, 1)
  for (col in c("GENDER", "STUDY", "LLOQ")) {
    sim[[col]] <- rep(obs[[col]], nrep)
  }
  rownames(obs) <- NULL
  rownames(sim) <- NULL
  list(obs = obs, sim = sim)
}

# The paired and the unpaired VPC of unpaired_bundled(). `steps` is a function
# of the object after simulated() that applies the remaining verbs; `...` goes
# to observed().
unpaired_both <- function(steps, ..., d = unpaired_bundled()) {
  p <- simulated(observed(d$obs, x = TIME, yobs = DV, ...), d$sim, ysim = DV)
  u <- simulated(
    observed(d$obs, x = TIME, yobs = DV, ...), d$sim,
    ysim = DV, paired = FALSE, xsim = TIME, repl = REP
  )
  list(p = steps(p), u = steps(u))
}

# The statistics of the two objects of unpaired_both() are the same.
expect_same_vpc <- function(r) {
  testthat::expect_equal(as.data.frame(r$u$stats), as.data.frame(r$p$stats), tolerance = 1e-12)
  testthat::expect_equal(as.data.frame(r$u$pctblq), as.data.frame(r$p$pctblq), tolerance = 1e-12)
  testthat::expect_equal(r$u$obs$ypc, r$p$obs$ypc, tolerance = 1e-12)
  testthat::expect_equal(r$u$sim$ypc, r$p$sim$ypc, tolerance = 1e-12)
  invisible(r)
}

# A hand-made unpaired data set. Observed: four subjects at two visits, with
# the actual time and a PRED. Simulated: three replicates in which the
# subjects have other times, and other numbers of rows per visit (five rows at
# visit 1 and three at visit 2 in each replicate), and another PRED.
unpaired_hand <- function() {
  od <- data.frame(
    ID = rep(1:4, 2), VISIT = rep(c(1, 2), each = 4),
    TIME = c(0.9, 1.0, 1.1, 1.2, 1.9, 2.0, 2.1, 2.2),
    DV = c(10, 20, 30, 40, 1, 2, 3, 4),
    PRED = c(8, 10, 12, 14, 2, 2, 4, 4)
  )
  one <- data.frame(
    ID = c(1, 1, 2, 3, 4, 1, 2, 3), VISIT = c(1, 1, 1, 1, 1, 2, 2, 2),
    TIME = c(0.8, 1.3, 1.0, 1.1, 1.4, 1.8, 2.0, 2.3),
    PRED = c(10, 20, 30, 40, 50, 3, 6, 9)
  )
  sd <- rbind(
    cbind(REP = 1, one, DV = c(11, 21, 31, 41, 51, 5, 6, 7)),
    cbind(REP = 2, one, DV = c(12, 22, 32, 42, 52, 1, 3, 5)),
    cbind(REP = 3, one, DV = c(13, 23, 33, 43, 53, 2, 4, 6))
  )
  list(od = od, sd = sd)
}

# The object of unpaired_hand() after simulated(paired = FALSE).
unpaired_hand_vpc <- function(d = unpaired_hand(), ...) {
  simulated(
    observed(d$od, x = TIME, yobs = DV, ...), d$sd,
    ysim = DV, paired = FALSE, xsim = TIME, repl = REP
  )
}

# The percentiles of a VPC by hand: `yobs` and `ysim` are the values that take
# part, `bobs` and `bsim` their bins and `rsim` the replicate of each
# simulated value. Returns a data frame in the layout of o$stats, without
# xbin.
hand_stats <- function(yobs, bobs, ysim, bsim, rsim, qpred = c(0.05, 0.5, 0.95),
                       qconf = c(0.05, 0.5, 0.95)) {
  out <- NULL
  for (b in sort(unique(bobs))) {
    persim <- vapply(
      split(ysim[bsim == b], rsim[bsim == b]),
      function(y) stats::quantile(y, qpred, names = FALSE, na.rm = TRUE),
      numeric(length(qpred))
    )
    ci <- apply(persim, 1, stats::quantile, probs = qconf, names = FALSE, na.rm = TRUE)
    out <- rbind(out, data.frame(
      bin = b, qname = paste0("q", qpred),
      y = stats::quantile(yobs[bobs == b], qpred, names = FALSE, na.rm = TRUE),
      lo = ci[1, ], md = ci[2, ], hi = ci[3, ]
    ))
  }
  out
}

# o$stats in the layout of hand_stats().
stats_frame <- function(o) {
  s <- as.data.frame(o$stats)
  data.frame(
    bin = as.numeric(as.character(s$bin)), qname = as.character(s$qname),
    y = s$y, lo = s$lo, md = s$md, hi = s$hi
  )
}
