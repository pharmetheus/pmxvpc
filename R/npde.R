#' Normalized Prediction Distribution Errors
#'
#' @details The decorrelation (\code{ewres}, \code{npde}) of the observations
#'   of an individual uses the Cholesky factor of their covariance across the
#'   replicates, in the order in which the records are supplied, so the
#'   decorrelated values depend on that order. Supply the data sorted by ID and
#'   then by time (\code{x}, if given in \code{observed()}); a warning is given
#'   when the records of an ID are clearly not in increasing order of \code{x}. The decorrelation also needs more
#'   replicates than there are observations for any individual.
#'
#' @param o A tidyvpc object.
#' @param id A vector of IDs. Used to associate observations \code{y} that
#' originate from the same individual. Evaluated in the \code{data.frame}
#' \code{data}.
#' @param data A \code{data.frame}.
#' @param smooth Should a uniform random perturbation be used to smooth the pd/pde values?
#' @param ... Not used; must be empty. An unknown or misspelt named argument is an error.
#'
#' @references
#'
#' Brendel, K., Comets, E., Laffont, C., Laveille, C. & Mentrée, F. Metrics
#' for external model evaluation with an application to the population
#' pharmacokinetics of gliclazide.  Pharm. Res. (2006) 23(9), 2036–2049.
#'
#' Nguyen, T.H.T., et al. Model evaluation of continuous data pharmacometric
#' models: metrics and graphics.  CPT Pharmacometrics Syst. Pharmacol. (2017)
#' 6(2), 87–109; doi:10.1002/psp4.12161.
#'
#' @examples
#' \donttest{
#' require(magrittr)
#' require(ggplot2)
#'
#' obs <- obs_data[MDV == 0]
#' sim <- sim_data[MDV == 0]
#'
#' npde <- observed(obs, x = NULL, yobs = DV) %>%
#'   simulated(sim, ysim = DV) %>%
#'   npde(id = ID)
#'
#' vpc <- observed(npde$npdeobs, x = epred, yobs = npde) %>%
#'   simulated(npde$npdesim, ysim = npde) %>%
#'   binning("eqcut", nbins = 10) %>%
#'   vpcstats()
#'
#' vpcplot(vpc) +
#'   labs(x = "Simulation-based Population Prediction", y = "Normalized Prediction Distribution Error")
#' }
#'
#' @export
npde <- function(o, ...) UseMethod("npde")

#' @rdname npde
#' @export
npde.tidyvpcobj <- function(o, id, data = o$data, smooth = FALSE, ...) {
  rlang::check_dots_empty()
  rn <- y <- iter <- V1 <- x <- NULL
  .stopIfDropout(o, "npde()")
  .stopIfUnpaired(o, "npde()")

  if (missing(id)) {
    id <- o$id
  } else {
    id <- rlang::eval_tidy(rlang::enquo(id), data)
  }
  if (is.null(id)) {
    stop("No id specified")
  }

  niter <- nrow(o$sim) / nrow(o$obs)

  # The decorrelation depends on the order of the records within an ID
  if (!is.null(o$obs$x)) {
    xid <- data.table(id = rep(id, length.out = nrow(o$obs)), x = o$obs$x)
    # Not (nearly) increasing: the rank correlation of position and x within
    # the ID is below 0.9. Small inversions, as in the bundled data where x is
    # the actual time within a nominal time order, are fine.
    unsorted <- xid[
      ,
      list(V1 = .N >= 3 &&
        suppressWarnings(
          stats::cor(seq_len(.N), x, method = "spearman", use = "complete.obs")
        ) < 0.9),
      by = id
    ]
    unsorted[is.na(V1), V1 := FALSE]
    if (any(unsorted$V1)) {
      warning(
        "x is not sorted within ID: ",
        paste(utils::head(unsorted[V1 == TRUE]$id, 3), collapse = ", "),
        if (sum(unsorted$V1) > 3) ", ...",
        ". The decorrelated residuals (ewres, npde) depend on the order of ",
        "the records within an ID: supply the data sorted by ID and time ",
        "(in observed() and simulated()).",
        call. = FALSE
      )
    }
  }

  calc.npde <- function(dv, iter, smooth = FALSE, id.label = NULL) {
    yobs <- dv[iter == 0]
    nobs <- length(yobs)
    niter <- max(iter) # = length(dv)/nobs - 1
    ysim <- matrix(dv[iter != 0], nrow = nobs, ncol = niter)

    # -- Non-decorrelated --

    pd.obs <- apply(ysim < yobs, 1, mean)

    # Handle extremes
    if (isTRUE(smooth)) {
      u <- runif(nobs, 0, 1 / niter)
      pd.obs[pd.obs == 1] <- rep(1 - (1 / niter), len = sum(pd.obs == 1))
      pd.obs <- pd.obs + u
    } else {
      pd.obs[pd.obs == 0] <- 1 / (2 * niter)
      pd.obs[pd.obs == 1] <- 1 - 1 / (2 * niter)
    }

    # Normalize
    npd.obs <- qnorm(pd.obs)

    # Compute for simulated data
    r <- t(apply(ysim, 1, rank))
    pd.sim <- r / (niter + 1) # +1 prevents Inf after normalization
    npd.sim <- qnorm(pd.sim)

    # -- Decorrelated --

    epred <- apply(ysim, 1, mean)
    ec <- cov(t(ysim))
    # Decorrelation as in the npde package: with ec = t(R) %*% R (R =
    # chol(ec)), t(solve(R)) %*% (y - epred) has the identity as its covariance.
    # In future, should we consider different decorrelation methods?
    ec.chol <- tryCatch(chol(ec), error = function(e) {
      stop(
        "The covariance of the simulated observations of ID ", id.label,
        " cannot be decorrelated (", nobs, " observations, ", niter,
        " replicates): npde() needs more replicates than observations for ",
        "every individual (and no duplicated records). Simulate more ",
        "replicates.",
        call. = FALSE
      )
    })
    ec.chol.inv <- solve(ec.chol)

    eres <- yobs - epred
    esres <- ysim - epred

    ewres <- drop(t(ec.chol.inv) %*% eres)
    eswres <- t(ec.chol.inv) %*% esres

    pde.obs <- apply(eswres < ewres, 1, mean)

    # Handle extremes
    if (isTRUE(smooth)) {
      # Can use the same uniform as for pd, no need to call runif again
      pde.obs[pde.obs == 1] <- rep(1 - (1 / niter), len = sum(pde.obs == 1))
      pde.obs <- pde.obs + u
    } else {
      pde.obs[pde.obs == 0] <- 1 / (2 * niter)
      pde.obs[pde.obs == 1] <- 1 - 1 / (2 * niter)
    }

    # Normalize
    npde.obs <- qnorm(pde.obs)

    # Compute for simulated data
    r <- t(apply(eswres, 1, rank))
    pde.sim <- r / (niter + 1) # +1 prevents Inf after normalization
    npde.sim <- qnorm(pde.sim)

    data.table(
      iter = iter,
      epred = epred,
      eres = c(eres, esres),
      ewres = c(ewres, eswres),
      npd = c(npd.obs, npd.sim),
      npde = c(npde.obs, npde.sim)
    )
  }

  obssim <- data.table(
    y = c(o$obs$y, o$sim$y),
    id = rep(id, length.out = (niter + 1) * nrow(o$obs)),
    iter = rep(0:niter, each = nrow(o$obs))
  )

  obssim <- obssim[, rn := (seq_len(.N))][,
    cbind(rn, calc.npde(y, iter, smooth = smooth, id.label = .BY$id)),
    by = id
  ][order(rn)][, rn := NULL]

  npdeobs <- obssim[iter == 0]
  npdesim <- obssim[iter != 0]

  update(o, npdeobs = npdeobs, npdesim = npdesim)
}

# vim: ts=2 sw=2 et
