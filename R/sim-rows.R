# The simulated rows of a VPC object --------------------------------------------
#
# With paired rows, every replicate has exactly the rows of the observed data,
# stacked replicate by replicate, so a simulated row has the stratum, the bin,
# the limits of quantification and the PRED of the observed row at the same
# position. The functions below return these values with one element (or row)
# per simulated row. The binned continuous statistics read the simulated side
# only through them, and so do not depend on how the simulated rows relate to
# the observed rows.

# Values with one element per observed row, repeated once per replicate.
.recycleObs <- function(o, x) {
  rep(x, length.out = nrow(o$sim))
}

# The stratification variables and the bin of every simulated row, as a
# data.table with the columns of o$.stratbin.
.simStratbin <- function(o) {
  stratbin <- o$.stratbin
  stratbin[.recycleObs(o, seq_len(nrow(stratbin)))]
}

# The lower and the upper limit of quantification of every simulated row;
# -Inf and Inf where no limit is declared.
.simLimits <- function(o) {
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
