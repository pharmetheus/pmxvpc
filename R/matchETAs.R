#' Match drawn ETA sets to the subjects of the observed data for a pmVPC
#'
#' The first step of a propensity-score-matched VPC (pmVPC). When doses, dosing
#' intervals or sampling times were adapted to measured concentrations, the
#' design of each subject holds information about the individual parameters.
#' A VPC with random effects drawn at random is then biased, even for a correct
#' model. In a pmVPC, each observed subject is given the drawn set of random
#' effects (ETAs) closest to the estimated ETAs of that subject. The design is
#' simulated with these ETAs, and the VPC of the simulations is an ordinary
#' VPC. Despite the name of the method, no propensity score is estimated.
#'
#' In each replicate, one complete set of ETAs per subject is drawn from a
#' multivariate normal distribution with mean zero and covariance `omega`. The
#' drawn sets are matched to the subjects by optimal one-to-one matching without
#' replacement, on the Mahalanobis distance between the drawn and the estimated
#' ETAs named in `match`. The covariance matrix of the distance is the pooled
#' within-group covariance of the drawn and the estimated ETAs. The matching is
#' done with [MatchIt::matchit()] (`method = "optimal"`,
#' `distance = "mahalanobis"`, `replace = FALSE`), the call of the reference
#' implementation of the authors of the method
#' (<https://github.com/InsightRX/vpc_and_rwd_pmVPC>). Every drawn set is given
#' to exactly one subject, and the matching is done again in every replicate.
#' When `match` names only some of the ETAs, the other ETAs are not used in the
#' matching, and each subject gets them from the drawn set chosen for it.
#'
#' A pmVPC is made in three steps:
#'
#' 1. `matchETAs()` is called with the ETAs estimated for the observed data, for
#'    example from a NONMEM `$TABLE` with `FIRSTONLY` after an estimation step
#'    with `MAXEVAL=0`.
#' 2. The observed design is simulated once per replicate, with the individual
#'    parameters computed from the ETAs that `matchETAs()` gave each subject. In
#'    NONMEM, these ETAs are merged into the data set by replicate and ID, and
#'    the code of the model uses the data items in place of `ETA(n)`.
#' 3. An ordinary VPC is made of the observed data and the simulations, with
#'    [observed()], [simulated()] and [vpcstats()].
#'
#' The method is under research. The estimates of subjects with few
#' observations are shrunk towards zero, and nothing is done about that.
#' Between-occasion ETAs are not matched and are simulated as usual.
#'
#' The function needs the packages MatchIt and optmatch, which are suggested by
#' pmxvpc and not installed with it.
#'
#' @param etas A data frame with the ID column and one column per ETA, in the
#'   order of the rows of `omega`, and no other columns. A subject may have
#'   several rows, for example one per record of a NONMEM table, when all rows
#'   of the subject have the same ETAs; one row per subject is kept.
#' @param omega The full variance-covariance matrix (OMEGA) of the ETAs, with
#'   the covariances, as a
#'   symmetric, positive definite matrix. When the matrix has row or column
#'   names, they must be the names of the ETA columns of `etas`, in the same
#'   order.
#' @param id The name of the ID column of `etas`.
#' @param match The names of the ETA columns to match on. The default `NULL`
#'   matches on all ETAs.
#' @param nrep The number of replicates.
#' @param seed A seed for the random draws, or `NULL`. With a seed, the result
#'   is reproducible, and the state of the random number generator of the
#'   session is restored when the function returns.
#'
#' @return A data frame with one row per subject and replicate: the replicate
#'   number in the column `REP`, the ID, and the complete set of drawn ETAs
#'   handed to that subject, under the names of the ETA columns of `etas`. The
#'   rows are sorted by replicate, and within a replicate the subjects are in
#'   the order of `etas`.
#'
#' @references Keizer R, Bergstrand M, Hughes J. Visual Predictive Checks for
#'   Real-World Data using Propensity-Score-Matching. PAGE 34 (2026), abstract
#'   12128. <https://www.page-meeting.org/?abstract=12128>
#'
#'   Hughes JH, Bergstrand M, Keizer RJ. The visual predictive check and
#'   real-world data. Clin Pharmacol Ther. 2026;120(2):394-398.
#'   \doi{10.1002/cpt.70306}
#'
#' @seealso The vignette "3. Deep Dive: propensity-score-matched VPCs", with
#'   the complete example.
#'
#' @export
#' @examplesIf requireNamespace("MatchIt", quietly = TRUE) && requireNamespace("optmatch", quietly = TRUE)
#' # The ETAs estimated for the subjects of the observed data.
#' head(pm_etas)
#'
#' omega <- matrix(c(0.25, 0, 0, 0.09), 2, 2)
#' matched <- matchETAs(pm_etas, omega = omega, nrep = 5, seed = 123)
#' head(matched)
#'
#' # Matching on the ETA of clearance only.
#' matchETAs(pm_etas, omega = omega, match = "ETA1", nrep = 2, seed = 123)
matchETAs <- function(etas, omega, id = "ID", match = NULL, nrep, seed = NULL) {
  missing_pkgs <- .pmvpc_missing()
  if (length(missing_pkgs) > 0) {
    stop(
      "matchETAs() needs the packages MatchIt and optmatch. Not installed: ",
      paste(missing_pkgs, collapse = ", "), ".",
      call. = FALSE
    )
  }
  etas <- .checkETAs(etas, id = id)
  eta_names <- setdiff(names(etas), id)
  omega <- .checkOmega(omega, eta_names)
  if (is.null(match)) {
    match <- eta_names
  }
  if (!is.character(match) || length(match) == 0 || anyNA(match)) {
    stop("`match` must be a character vector of ETA column names.", call. = FALSE)
  }
  unknown <- setdiff(match, eta_names)
  if (length(unknown) > 0) {
    stop(
      "`match` names columns that are not ETA columns of `etas`: ",
      paste(unknown, collapse = ", "), ".",
      call. = FALSE
    )
  }
  if (missing(nrep) || !is.numeric(nrep) || length(nrep) != 1 || is.na(nrep) ||
    nrep < 1 || nrep != round(nrep)) {
    stop("`nrep` must be one whole number of at least 1.", call. = FALSE)
  }
  if (!is.null(seed) && (!is.numeric(seed) || length(seed) != 1 || is.na(seed))) {
    stop("`seed` must be NULL or one number.", call. = FALSE)
  }

  n <- nrow(etas)
  if (!is.null(seed)) {
    old_seed <- .getSeed()
    on.exit(.setSeed(old_seed), add = TRUE)
    set.seed(seed)
  }
  draws <- .drawETAs(n = n, omega = omega, nrep = nrep)

  est <- as.matrix(etas[, eta_names, drop = FALSE])
  match_idx <- match(match, eta_names)
  handed <- lapply(seq_len(nrep), function(r) {
    draws[[r]][.matchOne(est = est, draws = draws[[r]], match = match_idx), ,
      drop = FALSE
    ]
  })
  handed <- do.call(rbind, handed)
  colnames(handed) <- eta_names

  res <- data.frame(REP = rep(seq_len(nrep), each = n))
  res[[id]] <- rep(etas[[id]], nrep)
  res <- cbind(res, as.data.frame(handed))
  rownames(res) <- NULL
  res
}

# The suggested packages that matchETAs() needs and that are not installed. A
# function of its own, so that the tests can replace it.
.pmvpc_missing <- function() {
  pkgs <- c("MatchIt", "optmatch")
  pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
}

# The state of the random number generator of the session, NULL when none has
# been set, and its restoration. Used so that a seed given to matchETAs() leaves
# the random numbers of the session as they were.
.getSeed <- function() {
  if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
    get(".Random.seed", envir = globalenv(), inherits = FALSE)
  }
}

.setSeed <- function(seed_state) {
  if (is.null(seed_state)) {
    if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
      rm(".Random.seed", envir = globalenv())
    }
  } else {
    assign(".Random.seed", seed_state, envir = globalenv())
  }
}

# Checks the table of estimated ETAs and returns it with one row per subject.
.checkETAs <- function(etas, id) {
  if (!is.data.frame(etas)) {
    stop("`etas` must be a data frame.", call. = FALSE)
  }
  etas <- as.data.frame(etas)
  if (!is.character(id) || length(id) != 1 || is.na(id)) {
    stop("`id` must be one column name.", call. = FALSE)
  }
  if (!id %in% names(etas)) {
    stop("`etas` has no column ", id, ", named in `id`.", call. = FALSE)
  }
  eta_names <- setdiff(names(etas), id)
  if (length(eta_names) == 0) {
    stop("`etas` has no ETA columns.", call. = FALSE)
  }
  if ("REP" %in% c(id, eta_names)) {
    stop(
      "`etas` has a column REP, the name of the replicate in the result.",
      call. = FALSE
    )
  }
  not_num <- eta_names[!vapply(etas[eta_names], is.numeric, logical(1))]
  if (length(not_num) > 0) {
    stop(
      "The ETA columns of `etas` must be numeric. Not numeric: ",
      paste(not_num, collapse = ", "), ".",
      call. = FALSE
    )
  }
  with_na <- names(etas)[vapply(etas, anyNA, logical(1))]
  if (length(with_na) > 0) {
    stop(
      "`etas` has missing values in the columns ",
      paste(with_na, collapse = ", "), ".",
      call. = FALSE
    )
  }
  etas <- unique(etas)
  dup <- duplicated(etas[[id]])
  if (any(dup)) {
    stop(
      "ID ", etas[[id]][which(dup)[1]], " has more than one set of ETAs in ",
      "`etas`. Each subject must have one set of ETAs.",
      call. = FALSE
    )
  }
  if (nrow(etas) < 2) {
    stop("`etas` must hold at least two subjects.", call. = FALSE)
  }
  rownames(etas) <- NULL
  etas
}

# Checks OMEGA against the names of the ETA columns and returns it without
# names.
.checkOmega <- function(omega, eta_names) {
  if (!is.matrix(omega) || !is.numeric(omega) || nrow(omega) != ncol(omega)) {
    stop("`omega` must be a square numeric matrix.", call. = FALSE)
  }
  if (anyNA(omega)) {
    stop("`omega` has missing values.", call. = FALSE)
  }
  if (length(eta_names) != nrow(omega)) {
    stop(
      "`etas` has ", length(eta_names), " ETA columns and `omega` has ",
      nrow(omega), " rows. They must be the same ETAs, in the same order.",
      call. = FALSE
    )
  }
  for (nm in list(rownames(omega), colnames(omega))) {
    if (!is.null(nm) && !identical(nm, eta_names)) {
      stop(
        "The names of `omega` (", paste(nm, collapse = ", "), ") are not the ",
        "ETA columns of `etas` in the same order (",
        paste(eta_names, collapse = ", "), ").",
        call. = FALSE
      )
    }
  }
  omega <- unname(omega)
  if (!isSymmetric(omega)) {
    stop("`omega` must be symmetric.", call. = FALSE)
  }
  ev <- eigen(omega, symmetric = TRUE, only.values = TRUE)$values
  if (min(ev) <= sqrt(.Machine$double.eps) * max(abs(ev), 1)) {
    stop(
      "`omega` must be positive definite. Leave out an ETA that is fixed to ",
      "zero.",
      call. = FALSE
    )
  }
  omega
}

# Draws `nrep` matrices of `n` ETA sets each from a multivariate normal
# distribution with mean zero and covariance `omega`.
.drawETAs <- function(n, omega, nrep) {
  k <- nrow(omega)
  r <- chol(omega)
  lapply(seq_len(nrep), function(i) {
    matrix(stats::rnorm(n * k), n, k) %*% r
  })
}

# One-to-one optimal matching of the drawn sets to the subjects on the columns
# `match` (indices). Returns, for each subject (row of `est`), the row of
# `draws` handed to it. The call of MatchIt::matchit() is the one of the
# reference implementation.
.matchOne <- function(est, draws, match) {
  n <- nrow(est)
  vars <- paste0("v", seq_along(match))
  comb <- as.data.frame(rbind(
    draws[, match, drop = FALSE],
    est[, match, drop = FALSE]
  ))
  names(comb) <- vars
  comb$type <- rep(c(0L, 1L), each = n)
  rownames(comb) <- c(paste0("d", seq_len(n)), paste0("s", seq_len(n)))
  m <- MatchIt::matchit(
    stats::as.formula(paste("type ~", paste(vars, collapse = " + "))),
    data = comb,
    method = "optimal",
    distance = "mahalanobis",
    replace = FALSE
  )
  mm <- m$match.matrix
  idx <- match(as.character(mm[paste0("s", seq_len(n)), 1]), paste0("d", seq_len(n)))
  if (anyNA(idx) || anyDuplicated(idx)) {
    stop("The matching did not hand each subject a drawn set of its own.",
      call. = FALSE
    )
  }
  idx
}
