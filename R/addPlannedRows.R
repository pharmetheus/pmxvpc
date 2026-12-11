#' Add the planned records after dropout to the observed data
#'
#' Prepares observed data for a dropout VPC with \code{\link{dropout}}. The
#' observed data usually hold only the records with an observation, while the
#' simulation data set holds every planned record, also the records after the
#' dropout of a subject. \code{addPlannedRows()} adds a row to the observed
#' data for each planned record without an observation, so that the observed
#' data have the rows of a simulated replicate, in the same order.
#'
#' @details Each observed row is matched to the row of \code{design} with the
#'   same values in the \code{by} columns. The result has one row for every row
#'   of \code{design}, in the order of \code{design}:
#'   \itemize{
#'   \item A row with an observed partner holds the observed row, and
#'   \code{flag} is 0.
#'   \item A row without an observed partner is a planned record after
#'   dropout. It takes the values of the design row in the columns that both
#'   data sets have (for example the time, the covariates, the prediction and
#'   the limits of quantification), a missing value in \code{dv} and in the
#'   columns that only the observed data have, and \code{flag} is 1.
#'   }
#'   The \code{by} columns must hold exactly the same values in the two data
#'   sets. A time that was written with fewer digits in one of them (as in a
#'   NONMEM table) must be rounded in the same way in both before the call.
#'
#'   It is an error if an observed row has no partner in \code{design}, if
#'   two rows of \code{design} or two observed rows have the same values in
#'   the \code{by} columns, or if a \code{by} column has missing values.
#'
#'   \code{addPlannedRows()} treats every design row without an observation
#'   as a record after dropout. A planned record that is missing for another
#'   reason, such as a missed visit of a subject who stayed in the study, is
#'   flagged as well: remove such rows from the observed and the simulated
#'   data, or set their flag to 0 and handle them as in a VPC without dropout.
#'
#' @title addPlannedRows
#' @param obs data.frame of the observed data: the records with an observation
#' @param design data.frame with the planned records: one replicate of the
#'   simulated data
#' @param by character vector with the names of the columns that identify a
#'   record in both data sets
#' @param dv name of the column of \code{obs} with the dependent variable; it
#'   is missing in the added rows
#' @param flag name of the flag column that is added: 0 for an observed
#'   record, 1 for an added one
#' @return The observed data with the planned records added, in the row order
#'   of \code{design}: a \code{data.table} if \code{obs} is one, otherwise a
#'   \code{data.frame}.
#' @examples
#' require(magrittr)
#'
#' # Observed data as they often are: only the records with an observation
#' obs <- dropout_obs[dropout_obs$MISS == 0, names(dropout_obs) != "MISS"]
#' nrow(obs)
#'
#' # One replicate of the simulated data has every planned record
#' design <- dropout_sim[dropout_sim$REP == 1, ]
#' obs <- addPlannedRows(obs, design, by = c("ID", "TIME"), dv = "CFB")
#' nrow(obs)
#' table(obs$MISS)
#'
#' vpc <- observed(obs, x = TIME / 168, yobs = CFB) %>%
#'   simulated(dropout_sim, ysim = CFB, check = c(ID, TIME)) %>%
#'   dropout(obs = MISS == 1, sim = MISS == 1) %>%
#'   binning(bin = TIME / 168) %>%
#'   vpcstats()
#' @seealso \code{\link{dropout}} \code{\link{observed}} \code{\link{simulated}}
#' @export
addPlannedRows <- function(obs, design, by = c("ID", "TIME"), dv = "DV",
                           flag = "MISS") {
  if (!is.data.frame(obs) || !is.data.frame(design)) {
    stop("`obs` and `design` must be data frames.", call. = FALSE)
  }
  if (!is.character(by) || length(by) == 0 || anyNA(by)) {
    stop("`by` must name the columns that identify a record, for example by = c(\"ID\", \"TIME\").", call. = FALSE)
  }
  for (arg in c("dv", "flag")) {
    value <- get(arg)
    if (!is.character(value) || length(value) != 1 || is.na(value)) {
      stop(sprintf("`%s` must be one column name.", arg), call. = FALSE)
    }
  }
  was.dt <- data.table::is.data.table(obs)
  obs <- as.data.frame(obs)
  design <- as.data.frame(design)

  for (col in by) {
    if (!col %in% names(obs)) {
      stop(sprintf("The `by` column `%s` is not in `obs`.", col), call. = FALSE)
    }
    if (!col %in% names(design)) {
      stop(sprintf("The `by` column `%s` is not in `design`.", col), call. = FALSE)
    }
    if (anyNA(obs[[col]]) || anyNA(design[[col]])) {
      stop(sprintf("The `by` column `%s` has missing values.", col), call. = FALSE)
    }
  }
  if (!dv %in% names(obs)) {
    stop(sprintf("The `dv` column `%s` is not in `obs`.", dv), call. = FALSE)
  }
  if (dv %in% by) {
    stop("`dv` cannot be one of the `by` columns.", call. = FALSE)
  }
  if (flag %in% names(obs)) {
    stop(
      sprintf("`obs` already has a column `%s`: give another name in `flag`.", flag),
      call. = FALSE
    )
  }

  key <- function(d) {
    do.call(paste, c(lapply(d[by], as.character), sep = "\r"))
  }
  # The values of the `by` columns of one row, for an error message.
  describe <- function(d, i) {
    paste0(by, " = ", vapply(d[by], function(v) format(v[i]), ""), collapse = ", ")
  }
  okey <- key(obs)
  dkey <- key(design)
  dup <- anyDuplicated(dkey)
  if (dup > 0) {
    stop(
      "Several rows of `design` have the same values in the `by` columns (",
      describe(design, dup), "). Give one replicate of the simulated data, ",
      "and `by` columns that identify a record.",
      call. = FALSE
    )
  }
  dup <- anyDuplicated(okey)
  if (dup > 0) {
    stop(
      "Several rows of `obs` have the same values in the `by` columns (",
      describe(obs, dup), ").",
      call. = FALSE
    )
  }
  nopartner <- which(!okey %in% dkey)
  if (length(nopartner) > 0) {
    stop(
      length(nopartner), " of the ", nrow(obs), " rows of `obs` have no row ",
      "in `design` with the same values in the `by` columns. The first is ",
      "row ", nopartner[1], " (", describe(obs, nopartner[1]), ").",
      call. = FALSE
    )
  }

  idx <- match(dkey, okey)
  added <- is.na(idx)
  out <- obs[idx, , drop = FALSE]
  rownames(out) <- NULL
  for (col in setdiff(intersect(names(obs), names(design)), dv)) {
    value <- design[[col]][added]
    if (is.factor(out[[col]])) {
      # keep the levels of the observed data, with any new ones after them
      levels(out[[col]]) <- union(levels(out[[col]]), as.character(value))
      value <- as.character(value)
    } else if (is.factor(value)) {
      value <- as.character(value)
    }
    out[[col]][added] <- value
  }
  out[[dv]][added] <- NA
  out[[flag]] <- as.integer(added)
  if (was.dt) data.table::setDT(out)
  out
}
