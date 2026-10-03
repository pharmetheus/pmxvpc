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
# optimal (.lpVertex()): the p rows (p = number of distinct x) nearest to a
# zero residual define a vertex b (a square linear system). b solves the LP
# when the dual has a point that is feasible (each value within its bounds:
# [tau - 1, tau] for a fidelity row, [-1/2, 1/2] for a penalty row) and
# complementary to b (at its bound on every row with a non-zero residual); the
# other rows fix those values and the p rows' values follow from a second
# square system.
#
# When rqss() has stopped far from the solution, this certificate fails. The
# LP is then solved with the slope allowed to change only at some x (the
# kinks of rqss()'s point), a small LP solved exactly by the simplex method
# (quantreg::rq.fit.br()); its solution is a vertex of the full LP, and a
# penalty row whose dual value it violates is an x where a change of slope
# lowers the objective: the (at most 10) most violated are added and the
# small LP solved again, until the certificate holds (column generation).
# As a last resort the full LP is solved with rq.fit.br() (dense, slow for
# many distinct x), whose answer is used even if the certificate fails (on a
# degenerate vertex).

# The exact fit of the quantile smoothing spline of y on x (no missing values,
# at least three distinct x) at every record, the number of records it
# interpolates (edf, |residual| < 1e-5 as rqss() counts) and the SIC that
# binless() minimises over log-lambda (that of AIC(rqss(...), k = -1)).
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

  v <- .lpVertex(lp, fit$coef)
  if (is.null(v$b)) {
    v <- .lpKinks(lp, xu, fit$coef)
  }
  b <- v$b
  if (is.null(b)) {
    Xd <- as.matrix(lp$X)
    Fm <- Xd[seq_len(lp$nr), , drop = FALSE]
    Am <- Xd[lp$nr + seq_len(np), , drop = FALSE]
    bbr <- .rqBr(
      rbind(Fm, Am / 2, -Am / 2),
      c(lp$Y[seq_len(lp$nr)], rep(0, 2 * np)),
      tau
    )
    b <- .lpVertex(lp, bbr)$b
    if (is.null(b)) {
      b <- bbr
    }
  }

  g <- b[1] + c(0, b[-1])
  fitted <- g[match(x, xu)]
  r <- y - fitted
  n <- length(y)
  fidelity <- sum(r * (tau - (r < 0)))
  edf <- sum(abs(r) < 1e-5)
  list(
    fitted = fitted,
    edf = edf,
    sic = -2 * n * (log(tau * (1 - tau)) - 1 - log(fidelity / n)) + log(n) * edf
  )
}

# The vertex of the LP min sum(loss(Y - X b)) (loss hi * r for r > 0, lo * r
# for r < 0, per row) nearest to the point b0: list(b, viol), b the vertex
# if it is certified optimal by a dual point (see above), else NULL; viol the
# rows whose dual value is outside its bounds, most violated first. A row
# outside the p whose residual is zero too (a degenerate vertex, e.g. at tied
# values) leaves its dual value free within its bounds; one such row is
# allowed for.
.lpVertex <- function(lp, b0, tol = 1e-8) {
  fail <- list(b = NULL, viol = integer())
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
  lob <- lp$lo[basis] - tol
  hib <- lp$hi[basis] + tol
  violations <- function(d) {
    excess <- pmax(lob - d, d - hib)
    out <- excess > 0
    basis[out][order(-excess[out])]
  }
  if (length(free) == 1) {
    # The basis duals are dB - k * t for the free row's dual t in [lo, hi]:
    # is there a t that keeps them all within their bounds? If not, the
    # violations are those with t at the bound of its residual's sign.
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
  viol <- violations(dB)
  if (length(viol) > 0) {
    return(list(b = NULL, viol = viol))
  }
  # The dual point found must prove optimality in full (accurately: a
  # near-singular basis can give a dual solve that is far off).
  list(b = if (.lpCertified(lp, b, d, tol)) b, viol = integer())
}

# TRUE when the dual point d proves b optimal for the LP: d within its bounds,
# X'd = 0 (relative to the size of its terms) and no duality gap (each row's
# loss equals d * r, i.e. d is at the bound of the sign of every non-zero
# residual r), to within tol.
.lpCertified <- function(lp, b, d, tol = 1e-8) {
  if (any(d < lp$lo - tol | d > lp$hi + tol)) {
    return(FALSE)
  }
  e <- abs(as.vector(Matrix::crossprod(lp$X, d)))
  if (any(e > tol * as.vector(Matrix::crossprod(abs(lp$X), abs(d))))) {
    return(FALSE)
  }
  r <- as.vector(lp$Y - lp$X %*% b)
  loss <- pmax(lp$hi * r, lp$lo * r)
  sum(loss - d * r) <= tol * sum(loss)
}

# Column generation (see above), from the kinks of the point b0: at most 100,
# those of the largest changes of slope among the penalty rows outside the p
# rows nearest to a zero residual. Each round adds the `add` most violated
# penalty rows: adding them all at once can make the small LP nearly as large
# as the full one. Returns .lpVertex()'s list; b is NULL when no certified
# solution was found in `maxit` rounds.
.lpKinks <- function(lp, xu, b0, add = 10, maxit = 50) {
  nr <- lp$nr
  p <- ncol(lp$X)
  dist <- abs(as.vector(lp$Y - lp$X %*% b0)) / lp$rownorm
  pen <- setdiff(order(dist)[-seq_len(p)], seq_len(nr))
  kinks <- utils::head(pen[order(-dist[pen])], 100) - nr
  v <- list(b = NULL, viol = integer())
  for (i in seq_len(maxit)) {
    v <- .lpVertex(lp, .lpRestricted(lp, xu, kinks))
    viol <- v$viol[v$viol > nr] - nr
    if (!is.null(v$b) || length(viol) == 0) {
      break
    }
    kinks <- sort(unique(c(kinks, utils::head(viol, add))))
  }
  v
}

# The solution of the LP for a curve whose slope changes only at the interior
# distinct x xu[kinks + 1] (penalty rows `kinks`), by rq.fit.br(), in rqss()'s
# coefficients (the value at xu[1], then the differences from it). The
# unknowns are the values of the curve at its knots (the ends and the kinks);
# the curve at xu is their linear interpolation.
.lpRestricted <- function(lp, xu, kinks) {
  p <- length(xu)
  knots <- sort(unique(c(1, kinks + 1, p)))
  Tm <- vapply(seq_along(knots), function(m) {
    stats::approx(xu[knots], as.numeric(seq_along(knots) == m), xout = xu)$y
  }, numeric(p))
  Bm <- rbind(Tm[1, ], sweep(Tm[-1, , drop = FALSE], 2, Tm[1, ]))
  XT <- as.matrix(lp$X %*% Bm)
  Fm <- XT[seq_len(lp$nr), , drop = FALSE]
  Am <- XT[lp$nr + kinks, , drop = FALSE]
  theta <- .rqBr(
    rbind(Fm, Am / 2, -Am / 2),
    c(lp$Y[seq_len(lp$nr)], rep(0, 2 * length(kinks))),
    lp$tau
  )
  as.vector(Bm %*% theta)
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

# quantreg::rq.fit.br() coefficients. Its warnings that the solution may be
# non-unique, or that it ended early, are not passed on: the solution is
# checked (.lpVertex()) or, as the last resort, used as it is.
.rqBr <- function(X, y, tau) {
  withCallingHandlers(
    rq.fit.br(X, y, tau = tau)$coefficients,
    warning = function(w) {
      if (grepl("nonunique|Premature end", conditionMessage(w))) {
        invokeRestart("muffleWarning")
      }
    }
  )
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
