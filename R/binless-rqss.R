# ---- Exact quantile smoothing splines ----------------------------------------
#
# binless() fits each percentile curve with quantreg::rqss(y ~ qss(x, lambda)):
# the curve g, linear between the distinct x, minimises
#   sum(rho_tau(y - g(x))) + lambda / 2 * sum(|change of slope of g|),
# a linear programme (LP) with one row per record (fidelity) and one per
# interior distinct x (penalty; rqss() gives these rows weight 1/2). rqss()
# solves it with a sparse interior-point method (rq.fit.sfn), which
#  - can stop early, when its sparse Cholesky factorisation meets tiny pivots
#    ("tiny diagonals replaced with Inf when calling blkfct"), at a point that
#    is not the solution: up to 10% off at a point on the bundled data;
#  - even when it converges, stops near the solution, not at it. The solution
#    is a vertex of the LP, where some residuals are exactly 0; near it they
#    are small but not below rqss()'s threshold of 1e-5, so rqss() undercounts
#    the interpolated points (its edf), and the SIC that chooses lambda
#    prefers such fits.
#
# .rqssExact() turns rqss()'s point into the exact solution and proves it
# optimal. The proof is a point d of the dual LP (one value per row) that is
# feasible (each value within its bounds: [tau - 1, tau] for a fidelity row,
# [-1/2, 1/2] for a penalty row; X'd = 0) and complementary to the solution
# b (at its bound on every row with a non-zero residual), checked in full
# (.lpCertified()).
#
# First (.lpVertex()): the p rows (p = number of distinct x) nearest to a
# zero residual at rqss()'s point define a vertex b (a square linear system);
# the other rows fix their dual values and the p rows' values follow from a
# second square system. This needs at most one row besides the p with a zero
# residual at b.
#
# When rqss() has stopped far from the solution, or the solution is a
# degenerate vertex (more rows than p with a zero residual, e.g. many records
# at one value: BLQ records stored as 0 or as the LLOQ, coarse rounding),
# that fails. The LP is then solved with the slope allowed to change only at
# some x (the kinks of rqss()'s point), a small LP solved exactly by the
# simplex method (quantreg::rq.fit.br()), which also gives a dual point of
# the small LP. Its solution is a vertex of the full LP, and its dual point
# extends to one of the full LP (the dual values of the other penalty rows
# follow from X'd = 0). A penalty row whose value is then outside its bounds
# is an x where a change of slope may lower the objective: the (at most 10)
# most violated are added and the small LP solved again, until the extended
# dual point proves the solution optimal (column generation).
#
# Column generation is bounded (rounds, size of the small LP). Should it end
# without a proof, the full LP is solved with rq.fit.br() if it is small;
# otherwise the best point at hand is used (never worse than rqss()'s).

# The exact fit of the quantile smoothing spline of y on x (no missing values,
# at least three distinct x) at every record, its effective dimension (edf,
# .rqssEdf()), its fidelity (the sum of rho_tau of the residuals) and the SIC
# that binless() minimises over log-lambda (that of AIC(rqss(...), k = -1),
# with this edf).
.rqssExact <- function(x, y, llam, tau) {
  w <- NULL
  # Identical records are one LP row with their count as weight, so that no
  # two rows of the LP are the same.
  d <- data.table(x = x, y = y)[, list(w = .N), by = c("x", "y")]
  fit <- .muffleSingularity(rqss(
    y ~ qss(x, lambda = exp(llam)),
    tau = tau,
    data = d,
    weights = w,
    control = sfn.control(warn.mesg = FALSE)
  ))
  lp <- list(X = .csrToSparse(fit$X), Y = fit$y, nr = nrow(d), tau = tau)
  np <- nrow(lp$X) - lp$nr
  lp$lo <- c(rep(tau - 1, lp$nr), rep(-0.5, np))
  lp$hi <- c(rep(tau, lp$nr), rep(0.5, np))
  lp$rownorm <- sqrt(Matrix::rowSums(lp$X^2))
  xu <- sort(unique(x))

  b <- .lpVertex(lp, fit$coef)$b
  if (is.null(b)) {
    cg <- .lpKinks(lp, xu, fit$coef)
    b <- cg$b
    if (is.null(b)) {
      b <- .lpLastResort(lp, xu, c(list(fit$coef), cg$cand))
    }
  }

  g <- b[1] + c(0, b[-1])
  fitted <- g[match(x, xu)]
  r <- y - fitted
  n <- length(y)
  fidelity <- sum(r * (tau - (r < 0)))
  edf <- .rqssEdf(xu, g)
  list(
    fitted = fitted,
    edf = edf,
    fidelity = fidelity,
    sic = -2 * n * (log(tau * (1 - tau)) - 1 - log(fidelity / n)) + log(n) * edf
  )
}

# The effective dimension of a fitted curve, values g at the distinct x xu:
# its number of kinks + 2 (Koenker, Ng and Portnoy 1994). At a vertex of the
# LP, p rows have a zero residual (p = number of distinct x): the penalty
# rows of the p - 2 - k interior x without a kink, and so k + 2 records the
# curve interpolates. rqss() counts those records (|residual| < 1e-5), which
# is the same number in general position but depends on the unit of the DV
# and counts every record of a tied value the curve rests on (e.g. BLQ
# records stored as 0), which the LP needs no more of. A kink is an interior
# x where the change of slope, as the distance of g from the hyperplane of
# no change there (|change of slope| / norm of its penalty row), is larger
# than 1e-10 of the largest |g|: unit-free in x and in the DV. Without a kink
# that distance is rounding error: below 1e-14 of the largest |g| in the
# fits checked when this was written (bundled and simulated data, BLQ
# records at 0, rounded DV, x in seconds to days, DV x 1e-6 to 1e6), where
# every kink was above 1e-8 (1e-8 with an offset of 100 times the range of
# the DV, otherwise above 1e-6).
.rqssEdf <- function(xu, g) {
  h <- diff(xu)
  ds <- diff(diff(g) / h)
  h1 <- h[-length(h)]
  h2 <- h[-1]
  dist <- abs(ds) / sqrt(1 / h1^2 + (1 / h1 + 1 / h2)^2 + 1 / h2^2)
  sum(dist > 1e-10 * max(abs(g))) + 2L
}

# The vertex of the LP min sum(loss(Y - X b)) (loss hi * r for r > 0, lo * r
# for r < 0, per row) nearest to the point b0: list(b), b the vertex if it is
# certified optimal by a dual point (see above), else NULL. A row outside the
# p whose residual is zero too (a degenerate vertex, e.g. at tied values)
# leaves its dual value free within its bounds; one such row is allowed for
# (more go to column generation).
.lpVertex <- function(lp, b0, tol = 1e-8) {
  fail <- list(b = NULL)
  X <- lp$X
  Y <- lp$Y
  p <- ncol(X)
  r <- as.vector(Y - X %*% b0)
  basis <- order(abs(r) / lp$rownorm)[seq_len(p)]
  XB <- X[basis, , drop = FALSE]
  b <- .solveOrNull(XB, Y[basis])
  if (is.null(b)) {
    return(fail)
  }
  # One step of iterative refinement: the penalty rows of close x make the
  # system badly conditioned.
  db <- .solveOrNull(XB, Y[basis] - as.vector(XB %*% b))
  if (!is.null(db)) {
    b <- b + db
  }
  r <- as.vector(Y - X %*% b)
  dist <- abs(r) / lp$rownorm
  if (max(dist[basis]) > tol * (1 + max(abs(b)))) {
    return(fail)
  }
  free <- setdiff(
    which(dist <= max(100 * max(dist[basis]), 1e-14 * (1 + max(abs(b))))),
    basis
  )
  if (length(free) > 1) {
    return(fail)
  }
  other <- -c(basis, free)
  d <- ifelse(r > 0, lp$hi, lp$lo)
  rhs <- -as.vector(Matrix::crossprod(X[other, , drop = FALSE], d[other]))
  dB <- .solveOrNull(Matrix::t(XB), rhs)
  if (is.null(dB)) {
    return(fail)
  }
  if (length(free) == 1) {
    # The basis duals are dB - k * t for the free row's dual t in [lo, hi]:
    # is there a t that keeps them all within their bounds?
    lob <- lp$lo[basis] - tol
    hib <- lp$hi[basis] + tol
    k <- .solveOrNull(Matrix::t(XB), as.vector(X[free, ]))
    if (is.null(k)) {
      return(fail)
    }
    pos <- k > 0
    neg <- k < 0
    tlo <- max(lp$lo[free], (dB - hib)[pos] / k[pos], (dB - lob)[neg] / k[neg])
    thi <- min(lp$hi[free], (dB - lob)[pos] / k[pos], (dB - hib)[neg] / k[neg])
    d[free] <- if (tlo <= thi) (tlo + thi) / 2 else d[free]
    dB <- dB - k * d[free]
  }
  d[basis] <- dB
  # The dual point found must prove optimality in full (accurately: a
  # near-singular basis can give a dual solve that is far off).
  list(b = if (.lpCertified(lp, b, d, tol)) b)
}

# TRUE when the dual point d proves b optimal for the LP: d within its bounds,
# X'd = 0 (relative to the size of its terms) and no duality gap (each row's
# loss equals d * r, i.e. d is at the bound of the sign of every non-zero
# residual r), to within tol; the gap also to within the rounding error of
# the residuals (large where the penalty rows of close x have large entries).
.lpCertified <- function(lp, b, d, tol = 1e-8) {
  if (any(d < lp$lo - tol | d > lp$hi + tol)) {
    return(FALSE)
  }
  # (plus the rounding error of dual values of order 1, for a column whose
  # terms are all near 0)
  aX <- abs(lp$X)
  e <- abs(as.vector(Matrix::crossprod(lp$X, d)))
  if (any(e > tol * as.vector(Matrix::crossprod(aX, abs(d))) +
    64 * .Machine$double.eps * Matrix::colSums(aX))) {
    return(FALSE)
  }
  r <- as.vector(lp$Y - lp$X %*% b)
  rerr <- 64 * .Machine$double.eps * (abs(lp$Y) + as.vector(aX %*% abs(b)))
  loss <- pmax(lp$hi * r, lp$lo * r)
  sum(loss - d * r) <= tol * sum(loss) + sum((lp$hi - lp$lo) * rerr)
}

# Column generation (see above), from the kinks of the point b0: at most 100,
# those of the largest changes of slope among the penalty rows outside the p
# rows nearest to a zero residual. Each round adds the `add` most violated
# penalty rows: adding them all at once can make the small LP nearly as large
# as the full one. Returns list(b, cand): b the certified solution, or NULL
# when there is none after `maxit` rounds or once the small LP would have more
# than `maxknots` unknowns (its simplex solution takes time of order rows *
# unknowns^2); cand the last solution of the small LP (a list, empty if none).
.lpKinks <- function(lp, xu, b0, add = 10, maxit = 50, maxknots = 400,
                     tol = 1e-8) {
  nr <- lp$nr
  p <- ncol(lp$X)
  dist <- abs(as.vector(lp$Y - lp$X %*% b0)) / lp$rownorm
  pen <- setdiff(order(dist)[-seq_len(p)], seq_len(nr))
  kinks <- sort(utils::head(pen[order(-dist[pen])], 100) - nr)
  out <- list(b = NULL, cand = list())
  for (i in seq_len(maxit)) {
    s <- .lpRestricted(lp, xu, kinks)
    if (is.null(s)) {
      break
    }
    out$cand <- list(s$b)
    d <- .lpDualExtend(lp, s$d)
    if (is.null(d)) {
      break
    }
    excess <- pmax(lp$lo - d, d - lp$hi)
    viol <- setdiff(which(excess > tol), nr + kinks)
    viol <- viol[viol > nr]
    if (length(viol) == 0) {
      # The vertex recomputed in the full LP's own terms, when its basis
      # gives a certificate (it is the more accurate), else this dual point.
      out$b <- .lpVertex(lp, s$b, tol)$b
      if (is.null(out$b) && .lpCertified(lp, s$b, d, tol)) {
        out$b <- s$b
      }
      break
    }
    kinks <- sort(c(kinks, utils::head(viol[order(-excess[viol])], add) - nr))
    if (length(kinks) + 2 > maxknots) {
      break
    }
  }
  out
}

# The solution of the LP for a curve whose slope changes only at the interior
# distinct x xu[kinks + 1] (penalty rows `kinks`), by rq.fit.br(), in rqss()'s
# coefficients (the value at xu[1], then the differences from it): list(b, d),
# d the dual point of the small LP as values for the rows of the full LP
# (fidelity rows and penalty rows `kinks`; NA for the other penalty rows);
# NULL if rq.fit.br() fails.
# The unknowns of the small LP are the values of the curve at its knots (the
# ends and the kinks); the curve at xu is their linear interpolation.
.lpRestricted <- function(lp, xu, kinks) {
  p <- length(xu)
  nr <- lp$nr
  knots <- sort(unique(c(1, kinks + 1, p)))
  Tm <- vapply(seq_along(knots), function(m) {
    stats::approx(xu[knots], as.numeric(seq_along(knots) == m), xout = xu)$y
  }, numeric(p))
  Bm <- rbind(Tm[1, ], sweep(Tm[-1, , drop = FALSE], 2, Tm[1, ]))
  XT <- as.matrix(lp$X %*% Bm)
  Fm <- XT[seq_len(nr), , drop = FALSE]
  Am <- XT[nr + kinks, , drop = FALSE]
  nk <- length(kinks)
  # rq.fit.br() can stop with an error ("Singular design matrix" on a
  # numerically singular design): no solution then.
  s <- tryCatch(
    .rqBr(
      rbind(Fm, Am / 2, -Am / 2),
      c(lp$Y[seq_len(nr)], rep(0, 2 * nk)),
      lp$tau
    ),
    error = function(e) NULL
  )
  if (is.null(s)) {
    return(NULL)
  }
  # Each penalty row enters the small LP twice (+-1/2, so that its loss is
  # |r| / 2); its dual value in the full LP is half the difference.
  d <- rep(NA_real_, nrow(lp$X))
  d[seq_len(nr)] <- s$dual[seq_len(nr)]
  d[nr + kinks] <- (s$dual[nr + seq_len(nk)] - s$dual[nr + nk + seq_len(nk)]) / 2
  theta <- .lpPolish(rbind(Fm, Am), c(lp$Y[seq_len(nr)], rep(0, nk)), s$coefficients)
  list(b = as.vector(Bm %*% theta), d = d)
}

# The vertex theta of an LP with dense rows A and responses y, recomputed from
# the rows with a zero residual: the simplex method's own arithmetic leaves it
# off by up to ~1e-8 relative on badly conditioned rows. The rows nearest to a
# zero residual are taken in that order, skipping any that depends on those
# before it (pivoted QR), and the square system solved with one step of
# iterative refinement. theta is returned unchanged when that fails or does
# not lower the sum of absolute residuals of those rows.
.lpPolish <- function(A, y, theta) {
  m <- length(theta)
  dist <- abs(y - as.vector(A %*% theta)) / sqrt(rowSums(A^2))
  cand <- utils::head(order(dist), 2 * m)
  q <- qr(t(A[cand, , drop = FALSE]))
  if (q$rank < m) {
    return(theta)
  }
  sel <- cand[q$pivot[seq_len(m)]]
  As <- A[sel, , drop = FALSE]
  th <- tryCatch(solve(As, y[sel]), error = function(e) NULL)
  if (is.null(th)) {
    return(theta)
  }
  dth <- tryCatch(solve(As, y[sel] - as.vector(As %*% th)), error = function(e) NULL)
  if (!is.null(dth)) {
    th <- th + dth
  }
  if (!all(is.finite(th)) ||
    sum(abs(y[sel] - As %*% th)) > sum(abs(y[sel] - As %*% theta))) {
    return(theta)
  }
  th
}

# The dual point d (NA for some penalty rows) completed so that X'd = 0: the
# penalty rows have full rank, so the missing values are the least-squares
# (here exact) solution of a sparse system. NULL if that fails.
.lpDualExtend <- function(lp, d) {
  miss <- which(is.na(d))
  if (length(miss) == 0) {
    return(d)
  }
  known <- which(!is.na(d))
  rhs <- -as.vector(Matrix::crossprod(lp$X[known, , drop = FALSE], d[known]))
  dm <- tryCatch(
    as.vector(Matrix::qr.coef(
      Matrix::qr(Matrix::t(lp$X[miss, , drop = FALSE])), rhs
    )),
    error = function(e) NULL,
    warning = function(w) NULL
  )
  if (is.null(dm) || !all(is.finite(dm))) {
    return(NULL)
  }
  d[miss] <- dm
  d
}

# The last resort, when column generation ends without a proof (in practice
# only on extremely badly conditioned LPs, e.g. x a few seconds apart in days
# with a large lambda): the full LP (every interior x a possible kink) by
# rq.fit.br() when it has at most `maxfull` unknowns, used if certified;
# otherwise the best by objective of that solution (if rq.fit.br() did not
# fail) and the points `cand` (a list: rqss()'s point, the last solution of
# column generation). It never fails.
.lpLastResort <- function(lp, xu, cand, maxfull = 200, tol = 1e-8) {
  p <- ncol(lp$X)
  s <- if (p <= maxfull) .lpRestricted(lp, xu, seq_len(p - 2))
  if (!is.null(s)) {
    if (.lpCertified(lp, s$b, s$d, tol)) {
      return(s$b)
    }
    cand <- c(cand, list(s$b))
  }
  obj <- vapply(cand, function(b) {
    r <- as.vector(lp$Y - lp$X %*% b)
    sum(pmax(lp$hi * r, lp$lo * r))
  }, numeric(1))
  cand[[which.min(obj)]]
}

# solve(A, b) for a sparse square A, or NULL when A is singular (an error or
# a warning from the sparse LU) or the solution is not finite.
.solveOrNull <- function(A, b) {
  s <- tryCatch(
    as.vector(Matrix::solve(A, b)),
    error = function(e) NULL,
    warning = function(w) NULL
  )
  if (is.null(s) || !all(is.finite(s))) NULL else s
}

# quantreg::rq.fit.br(): list(coefficients, dual), dual the dual point with
# values in [tau - 1, tau] (rq.fit.br() gives them shifted to [0, 1]). Its
# warnings that the solution may be non-unique, or that it ended early, are
# not passed on: the solution is checked (.lpCertified()).
.rqBr <- function(X, y, tau) {
  s <- withCallingHandlers(
    rq.fit.br(X, y, tau = tau),
    warning = function(w) {
      if (grepl("nonunique|Premature end", conditionMessage(w))) {
        invokeRestart("muffleWarning")
      }
    }
  )
  list(coefficients = s$coefficients, dual = s$dual - (1 - tau))
}

# Evaluates expr without SparseM's warning "singularity problem", which its
# sparse Cholesky factorisation gives inside rqss()'s solver (rq.fit.sfn) on a
# near-singular system (e.g. close x). It is about rqss()'s point, which the
# exact fit replaces. Every other warning is passed on.
.muffleSingularity <- function(expr) {
  withCallingHandlers(
    expr,
    warning = function(w) {
      if (identical(conditionMessage(w), "singularity problem")) {
        invokeRestart("muffleWarning")
      }
    }
  )
}

# A SparseM matrix.csr as a Matrix dgCMatrix.
.csrToSparse <- function(A) {
  Matrix::sparseMatrix(
    i = rep(seq_len(A@dimension[1]), diff(A@ia)),
    j = A@ja,
    x = A@ra,
    dims = A@dimension
  )
}
