#' Apply custom strata-specific or global bin centers to a pmxvpc object
#'
#' @param vpc_obj The VPC object (post-stratify, if applicable)
#' @param bins The output list from PMXbins::auto_binner, or a summary_stats dataframe
#' @param strat_col The name of the column used for stratification as a string (e.g., "DOSENF"). Default is NULL for unstratified VPCs.
#' @examples
#' require(magrittr)
#'
#' obs <- obs_data[MDV == 0]
#' sim <- sim_data[MDV == 0]
#'
#' # Bin midpoints, e.g. the summary_stats of a PMXbins binning
#' bins <- data.frame(bin_midpoint = c(0.5, 2, 6, 12, 24))
#'
#' vpc <- observed(obs, x = TIME, yobs = DV) %>%
#'   simulated(sim, ysim = DV) %>%
#'   applyPMXbins(bins) %>%
#'   vpcstats()
#' @export
applyPMXbins <- function(vpc_obj, bins, strat_col = NULL) {
  # 1. Safely extract the dataframe from the PMXbins object
  bin_df <- if (is.list(bins) && "summary_stats" %in% names(bins)) {
    bins$summary_stats
  } else if (is.data.frame(bins)) {
    bins
  } else {
    stop("The 'bins' argument must be a PMXbins list output or a dataframe.")
  }

  # 2. Validate the midpoint column exists
  if (!("bin_midpoint" %in% names(bin_df))) {
    stop("Column 'bin_midpoint' not found in the bin data.")
  }

  # 3. Branch: Unstratified vs Stratified Binning
  if (is.null(strat_col)) {
    # --- UNSTRATIFIED (Population Level) ---
    current_centers <- unique(bin_df$bin_midpoint)

    # Inject the global binning layer into the VPC object
    vpc_obj <- vpc_obj %>%
      binning(
        bin = "centers",
        centers = current_centers
      )
  } else {
    # --- STRATIFIED ---
    if (!(strat_col %in% names(bin_df))) {
      stop(sprintf("Stratification column '%s' not found in the bin data.", strat_col))
    }

    unique_strata <- unique(bin_df[[strat_col]])

    for (stratum_val in unique_strata) {
      # Extract unique midpoints for this specific stratum
      current_centers <- unique(bin_df$bin_midpoint[bin_df[[strat_col]] == stratum_val])

      # Build the stratum list dynamically (e.g., list(DOSENF = "20 mg"))
      strat_list <- list()
      strat_list[[strat_col]] <- stratum_val

      # Inject the strata-specific binning layer into the VPC object
      vpc_obj <- vpc_obj %>%
        binning(
          stratum = strat_list,
          bin = "centers",
          centers = current_centers,
          by.strata = TRUE
        )
    }
  }

  return(vpc_obj)
}
