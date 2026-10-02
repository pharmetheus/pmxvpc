# An independent exact solution of the linear programme that
# quantreg::rqss(y ~ qss(x, lambda = exp(llam)), tau = tau) solves: the values
# g of the curve at the distinct x minimise
#   sum(rho_tau(y - g(x))) + exp(llam) / 2 * sum(|change of slope of g|)
# (rqss's penalty rows enter its LP with weight 1/2). Written as a plain
# quantile regression on a dense design built here, with the penalty rows twice
# (+-1/2), and solved by the simplex method (quantreg::rq.fit.br). Returns the
# fit at every x, the LP objective, the number of interpolated points (edf, as
# rqss counts it: |residual| < 1e-5) and the SIC binless() minimises.
exact_rqss <- function(x, y, llam, tau) {
  xu <- sort(unique(x))
  p <- length(xu)
  h <- diff(xu)
  Fm <- outer(match(x, xu), seq_len(p), "==") * 1
  A <- matrix(0, p - 2, p)
  for (k in seq_len(p - 2)) {
    A[k, k:(k + 2)] <- c(1 / h[k], -1 / h[k] - 1 / h[k + 1], 1 / h[k + 1])
  }
  A <- exp(llam) * A
  g <- suppressWarnings(quantreg::rq.fit.br(
    rbind(Fm, A / 2, -A / 2),
    c(y, rep(0, 2 * (p - 2))),
    tau = tau
  ))$coefficients
  fit <- drop(Fm %*% g)
  r <- y - fit
  fid <- sum(r * (tau - (r < 0)))
  n <- length(y)
  edf <- sum(abs(r) < 1e-5)
  list(
    fit = fit,
    objective = fid + sum(abs(A %*% g)) / 2,
    edf = edf,
    sic = -2 * n * (log(tau * (1 - tau)) - 1 - log(fid / n)) + log(n) * edf
  )
}

# The value of the same LP's objective for a fit (values at every x).
rqss_objective <- function(x, y, fit, llam, tau) {
  xu <- sort(unique(x))
  g <- fit[match(xu, x)]
  s <- diff(g) / diff(xu)
  r <- y - fit
  sum(r * (tau - (r < 0))) + exp(llam) / 2 * sum(abs(diff(s)))
}

# TRUE when quantreg's interior-point solver stops early on this fit (the
# "tiny diagonals replaced with Inf" case, or the iteration limit).
rqss_stops_early <- function(x, y, llam, tau) {
  qss <- quantreg::qss
  f <- quantreg::rqss(
    y ~ qss(x, lambda = exp(llam)),
    tau = tau, data = data.frame(x = x, y = y),
    control = quantreg::sfn.control(warn.mesg = FALSE)
  )
  f$ierr != 0 || f$it > 100
}
