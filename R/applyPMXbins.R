#' Apply PMXbins bin edges to a pmxvpc object
#'
#' Reproduces the bins of `PMXbins::auto_binner()` in a VPC. The edges in
#' `bins$bin_edges` are passed to `binning(bin = "breaks")` with
#' `right = TRUE`, since PMXbins bins are right-closed, `(a, b]`.
#'
#' For a stratified VPC, each stratum gets its own edges. The stratification
#' variables are taken from `bins$settings$stratify_by` and must be the same
#' as those given to `stratify()`. Bins built without stratification are
#' applied unchanged to every stratum.
#'
#' @param vpc_obj The VPC object (post-stratify, if applicable)
#' @param bins The output list from `PMXbins::auto_binner()`, or a data frame
#'   with columns `bin_lower`, `bin_upper` and any stratification columns
#' @param strat_col Names of the stratification columns in `bins`. Only needed
#'   when `bins` is a data frame and not all of the VPC's stratification
#'   variables should be used; by default they are taken from
#'   `bins$settings$stratify_by`, or for a data frame from the VPC.
#' @export
applyPMXbins <- function(vpc_obj, bins, strat_col = NULL) {

  bin_lower <- bin_upper <- NULL

  # 1. Extract the edge table and the stratification used to build it
  if (is.list(bins) && !is.data.frame(bins) && "bin_edges" %in% names(bins)) {
    bin_df <- as.data.frame(bins$bin_edges)
    bin_strat <- bins$settings$stratify_by
  } else if (is.list(bins) && !is.data.frame(bins) && "summary_stats" %in% names(bins)) {
    # Older PMXbins output; summary_stats omits empty bins
    bin_df <- as.data.frame(bins$summary_stats)
    bin_strat <- bins$settings$stratify_by
  } else if (is.data.frame(bins)) {
    bin_df <- as.data.frame(bins)
    bin_strat <- intersect(names(vpc_obj$strat), names(bin_df))
  } else {
    stop("The 'bins' argument must be a PMXbins list output or a dataframe.")
  }
  if (!is.null(strat_col)) {
    bin_strat <- strat_col
  }

  # 2. Validate the edge columns
  if (!all(c("bin_lower", "bin_upper") %in% names(bin_df))) {
    stop("Columns 'bin_lower' and 'bin_upper' not found in the bin data. Ensure you are using the updated PMXbins.")
  }
  if (anyNA(bin_df$bin_lower) || anyNA(bin_df$bin_upper)) {
    stop("'bin_lower' and 'bin_upper' cannot contain missing values.")
  }
  missing_cols <- setdiff(bin_strat, names(bin_df))
  if (length(missing_cols)) {
    stop(sprintf("Stratification column(s) %s not found in the bin data.",
                 paste0("'", missing_cols, "'", collapse = ", ")))
  }

  # 3. The bins must be stratified like the VPC, or not at all
  vpc_strat <- names(vpc_obj$strat)
  if (length(bin_strat) && !setequal(bin_strat, vpc_strat)) {
    stop(sprintf(
      "The bins are stratified by %s but the VPC is %s. Use the same stratification in auto_binner() and stratify().",
      paste(bin_strat, collapse = ", "),
      if (length(vpc_strat)) paste("stratified by", paste(vpc_strat, collapse = ", ")) else "not stratified"))
  }

  # 4. Unstratified bins: one set of edges for all observations (and strata)
  if (!length(bin_strat)) {
    current_breaks <- sort(unique(c(bin_df$bin_lower, bin_df$bin_upper)))
    return(pmxvpc::binning(vpc_obj, bin = "breaks", breaks = current_breaks,
                           by.strata = TRUE, right = TRUE))
  }

  # 5. Stratified bins: one set of edges per stratum, matched on the VPC's
  #    stratification columns (converted to their types in the VPC)
  bin_df <- bin_df[, c(vpc_strat, "bin_lower", "bin_upper"), drop = FALSE]
  for (col in vpc_strat) {
    v <- vpc_obj$strat[[col]]
    bin_df[[col]] <- if (is.numeric(v)) as.numeric(as.character(bin_df[[col]])) else as.character(bin_df[[col]])
  }
  bin_dt <- data.table::as.data.table(bin_df)
  breaks_dt <- bin_dt[, list(breaks = sort(unique(c(bin_lower, bin_upper)))), by = vpc_strat]

  vpc_strata <- unique(data.table::as.data.table(lapply(vpc_obj$strat, function(v) {
    if (is.numeric(v)) v else as.character(v)
  })))
  no_edges <- vpc_strata[!unique(breaks_dt[, vpc_strat, with = FALSE]), on = vpc_strat]
  if (nrow(no_edges)) {
    stop(sprintf("No bin edges for VPC stratum/strata: %s",
                 paste(do.call(paste, c(no_edges, sep = ".")), collapse = ", ")))
  }

  pmxvpc::binning(vpc_obj, bin = "breaks", breaks = as.data.frame(breaks_dt),
                  by.strata = TRUE, right = TRUE)
}
