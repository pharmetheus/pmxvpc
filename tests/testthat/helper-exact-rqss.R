# An independent exact solution of the linear programme that
# quantreg::rqss(y ~ qss(x, lambda = exp(llam)), tau = tau) solves: the values
# g of the curve at the distinct x minimise
#   sum(rho_tau(y - g(x))) + exp(llam) / 2 * sum(|change of slope of g|)
# (rqss's penalty rows enter its LP with weight 1/2). Written as a plain
# quantile regression on a dense design built here, with the penalty rows twice
# (+-1/2), and solved by the simplex method (quantreg::rq.fit.br). Returns the
# fit at every x, the LP objective, the edf (the number of kinks of the curve
# + 2: a distinct x where its slope changes by more than 1e-7 of the largest
# |value| of the curve per unit of the mean of the neighbouring spacings), the
# number of interpolated records (|residual| < 1e-5, as rqss() counts its edf)
# and the SIC binless() minimises.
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
  ds <- diff(diff(g) / h)
  kinks <- sum(abs(ds) * (h[-1] + h[-(p - 1)]) / 2 > 1e-7 * max(abs(g)))
  edf <- kinks + 2
  list(
    fit = fit,
    objective = fid + sum(abs(A %*% g)) / 2,
    edf = edf,
    interpolated = sum(abs(r) < 1e-5),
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

# The LP as pmxvpc's exact fit sets it up from rqss() (identical records
# merged with their count as weight; rqss()'s design rows, fidelity then
# penalty; dual bounds [tau - 1, tau] and [-1/2, 1/2]), and rqss()'s
# coefficients.
rqss_lp <- function(x, y, llam, tau) {
  qss <- quantreg::qss
  d <- data.table::data.table(x = x, y = y)[, list(w = .N), by = c("x", "y")]
  f <- quantreg::rqss(
    y ~ qss(x, lambda = exp(llam)),
    tau = tau, data = d, weights = w,
    control = quantreg::sfn.control(warn.mesg = FALSE)
  )
  X <- Matrix::sparseMatrix(
    i = rep(seq_len(f$X@dimension[1]), diff(f$X@ia)),
    j = f$X@ja, x = f$X@ra, dims = f$X@dimension
  )
  nr <- nrow(d)
  np <- nrow(X) - nr
  list(
    lp = list(
      X = X, Y = f$y, nr = nr, tau = tau,
      lo = c(rep(tau - 1, nr), rep(-0.5, np)),
      hi = c(rep(tau, nr), rep(0.5, np)),
      rownorm = sqrt(Matrix::rowSums(X^2))
    ),
    coef = f$coef
  )
}

# The fit at every x from rqss()'s coefficients b (the value at the smallest
# x, then the differences from it).
coef_fit <- function(b, x) {
  g <- b[1] + c(0, b[-1])
  g[match(x, sort(unique(x)))]
}

# Records every LP that pmxvpc solves with the simplex method (its number of
# unknowns) while `code` runs.
lp_sizes <- function(code) {
  rec <- new.env()
  rec$ncol <- integer()
  suppressMessages(trace(
    ".rqBr",
    tracer = bquote(assign("ncol", c(.(rec)$ncol, ncol(X)), envir = .(rec))),
    where = asNamespace("pmxvpc"), print = FALSE
  ))
  on.exit(suppressMessages(untrace(".rqBr", where = asNamespace("pmxvpc"))))
  force(code)
  rec$ncol
}

# The minimum that binless()'s log-lambda search documents: the criterion
# `crit(llam)` (Inf for an unusable fit) on the grid of step 0.05 over
# `interval` (both ends included; by default log(range of x) + c(-10, 4)),
# from the upper end down, stopping at the first Inf.
llam_search_min <- function(crit, x, interval = log(diff(range(x))) + c(-10, 4)) {
  grid <- seq(interval[1], interval[2], by = 0.05)
  if (grid[length(grid)] < interval[2]) {
    grid <- c(grid, interval[2])
  }
  best <- Inf
  for (l in rev(grid)) {
    v <- crit(l)
    if (!is.finite(v)) {
      break
    }
    best <- min(best, v)
  }
  best
}

# The same with the SIC of the exact fits (exact_rqss()), computed here
# independently: a fit is unusable when its edf is above n / 2.
ref_search_min <- function(x, y, tau, interval = log(diff(range(x))) + c(-10, 4)) {
  llam_search_min(function(l) {
    f <- exact_rqss(x, y, l, tau)
    if (f$edf > length(y) / 2 || !is.finite(f$sic)) Inf else f$sic
  }, x, interval)
}
