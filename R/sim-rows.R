# The simulated rows of a VPC object --------------------------------------------
#
# With paired rows, every replicate has exactly the rows of the observed data,
# stacked replicate by replicate, so a simulated row has the stratum, the bin,
# the limits of quantification and the PRED of the observed row at the same
# position. With unpaired rows (simulated(paired = FALSE)) the simulated data
# have rows of their own, and these values are read from the simulated data
# and stored for the simulated rows. The functions below return the values
# with one element (or row) per simulated row. The binned continuous
# statistics read the simulated side only through them, and so do not depend
# on how the simulated rows relate to the observed rows.

# The simulated rows are declared as unpaired (simulated(paired = FALSE)).
.unpaired <- function(o) {
  identical(o$paired, FALSE)
}

# Stops in a part of the package that needs paired rows. `what` names the
# part, as the start of a sentence.
.stopIfUnpaired <- function(o, what) {
  if (.unpaired(o)) {
    stop(
      what, " cannot be used with unpaired rows (simulated(paired = FALSE)): ",
      "it needs simulated replicates with the rows of the observed data.",
      call. = FALSE
    )
  }
  invisible(o)
}

# Evaluate the expression `quo` of the argument `name` in the simulated data
# of an object with unpaired rows.
.evalSim <- function(o, quo, name) {
  tryCatch(
    rlang::eval_tidy(quo, o$simdata),
    error = function(e) {
      stop(
        sprintf(
          paste0(
            "`%s` could not be evaluated in the simulated data (%s). With ",
            "unpaired rows (simulated(paired = FALSE)), a variable used in ",
            "`%s` must be a column of the simulated data as well."
          ),
          name, conditionMessage(e), name
        ),
        call. = FALSE
      )
    }
  )
}

# The value of the argument `name` for every simulated row of an object with
# unpaired rows: one value for all rows, or a variable of the simulated data.
# NULL when the expression gives NULL.
.simSideValue <- function(o, quo, name) {
  value <- .evalSim(o, quo, name)
  n <- nrow(o$sim)
  if (is.null(value)) {
    return(NULL)
  }
  if (length(value) == 1) {
    return(rep(value, n))
  }
  if (length(value) != n) {
    stop(
      sprintf(
        paste0(
          "`%s` gives %d values in the simulated data, which have %d rows. ",
          "With unpaired rows (simulated(paired = FALSE)), `%s` must be one ",
          "value or a column of the simulated data as well."
        ),
        name, length(value), n, name
      ),
      call. = FALSE
    )
  }
  value
}

# Store, for the simulated rows of an object with unpaired rows, the limits
# of quantification and the PRED that observed(), censoring() and
# predcorrect() were given for the observed rows. The expressions are kept in
# o$.simq and evaluated in the simulated data.
.simSide <- function(o) {
  q <- o$.simq
  o <- .own(o, "sim")
  for (nm in c("lloq", "uloq")) {
    value <- if (!is.null(q[[nm]])) .simSideValue(o, q[[nm]], nm)
    if (!is.null(value)) {
      if (!is.numeric(value)) {
        stop(nm, " must be of type numeric in the simulated data", call. = FALSE)
      }
      data.table::set(o$sim, j = nm, value = value)
    }
  }
  if (!is.null(q$pred)) {
    o$simpred <- .simSideValue(o, q$pred, "pred")
  }
  o
}

# Values with one element per observed row, repeated once per replicate.
.recycleObs <- function(o, x) {
  rep(x, length.out = nrow(o$sim))
}

# The stratification variables and the bin of every simulated row, as a
# data.table with the columns of o$.stratbin.
.simStratbin <- function(o) {
  if (.unpaired(o)) {
    return(o$.simstratbin)
  }
  stratbin <- o$.stratbin
  stratbin[.recycleObs(o, seq_len(nrow(stratbin)))]
}

# The lower and the upper limit of quantification of every simulated row;
# -Inf and Inf where no limit is declared.
.simLimits <- function(o) {
  if (.unpaired(o)) {
    n <- nrow(o$sim)
    return(list(
      lloq = if (is.null(o$sim$lloq)) rep(-Inf, n) else o$sim$lloq,
      uloq = if (is.null(o$sim$uloq)) rep(Inf, n) else o$sim$uloq
    ))
  }
  nobs <- nrow(o$obs)
  col <- function(x, default) {
    if (is.null(x)) rep(default, nobs) else rep(x, length.out = nobs)
  }
  list(
    lloq = .recycleObs(o, col(o$obs$lloq, -Inf)),
    uloq = .recycleObs(o, col(o$obs$uloq, Inf))
  )
}

# The PRED of every simulated row. `pred` holds one PRED per observed row.
.simPred <- function(o, pred = o$pred) {
  .recycleObs(o, pred)
}

# The median PRED of the bin of every simulated row. `mpred` holds, for every
# observed row, the median PRED of its bin.
.simMedianPred <- function(o, mpred) {
  .recycleObs(o, mpred)
}

# The dropout flag of every observed row: TRUE for a record after dropout.
# FALSE for every row when no flags are declared.
.obsMiss <- function(o) {
  if (is.null(o$obs$miss)) rep(FALSE, nrow(o$obs)) else o$obs$miss
}

# The dropout flag of every simulated row: TRUE for a record after dropout.
# FALSE for every row when no flags are declared.
.simMiss <- function(o) {
  if (is.null(o$sim$miss)) rep(FALSE, nrow(o$sim)) else o$sim$miss
}
