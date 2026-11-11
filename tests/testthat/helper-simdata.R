# Small simulated data set with a known structure: an observed table (ID x
# TIME, two groups GRP A/B with different PRED) and `nrep` replicates of it
# under the same model. Used by tests that compute their expectation by hand.
sim_small <- function(nid = 40, times = c(0.5, 1, 2, 4, 8, 12), nrep = 30,
                      seed = 1, jitter = FALSE) {
  set.seed(seed)
  od <- data.table::CJ(ID = seq_len(nid), TIME = times)
  od[, GRP := ifelse(ID %% 2 == 0, "A", "B")]
  od[, PRED := 100 * exp(-0.2 * TIME) * ifelse(GRP == "A", 1, 2) *
    (1 + 0.3 * (ID %% 5) / 5)]
  eta <- rnorm(nid, 0, 0.3)
  od[, DV := PRED * exp(eta[ID] + rnorm(.N, 0, 0.2))]
  sd <- data.table::rbindlist(lapply(seq_len(nrep), function(r) {
    e <- rnorm(nid, 0, 0.3)
    d <- data.table::copy(od)
    d[, REP := r]
    d[, DV := PRED * exp(e[ID] + rnorm(.N, 0, 0.2))]
    d
  }))
  if (jitter) {
    # a unique x for every record, so a stats row is one record
    od[, TIME := TIME + runif(.N, -0.2, 0.2)]
    sd[, TIME := rep(od$TIME, nrep)]
  }
  list(od = od, sd = sd)
}
